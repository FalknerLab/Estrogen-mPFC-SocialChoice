% LDA_distance_and_decoding_template.m
%
% Project population spike counts onto a linear discriminant (LDA) space that
% maximally separates behavioral states, measure how far apart the state
% clouds sit in that space (Euclidean / Mahalanobis distance between robust
% class centroids), and ask how well the same population decodes behavioral
% state on held-out data (k-fold cross-validated LDA -> linear SVM).
%
% One session is processed at a time; the sessions are then compared against
% each other (here, across hormone states of the same subject).
%
% ----------------------------------------------------------------------------
% INPUTS
% ----------------------------------------------------------------------------
% psth_sess
%   1 x nSessions cell array. Each cell is an [nUnits_s x nBins_s] matrix of
%   RAW SPIKE COUNTS: unit x time bin, one recording session per cell.
%     - bin width is time_bin_res (see Section 0)
%     - counts, not rates and not z-scored. The LDA centers the data itself,
%       so z-scoring changes nothing downstream, but the unit-inclusion
%       criterion in Section 2 is defined on raw counts.
%     - nUnits_s may differ across sessions (different units are recorded on
%       different days). nBins_s may differ too.
%
% behav_labels_sess
%   1 x nSessions cell array. Each cell is an [nBins_s x 1] (or 1 x nBins_s)
%   vector of integer behavioral state labels, one per bin of psth_sess{s}:
%       0 = no label assigned  -> dropped in Section 2, NOT a class
%       1 = behavioral state 1 (Male)      \
%       2 = behavioral state 2 (Female)     > the classes the LDA separates
%       3 = behavioral state 3 (Non-social)/
%   0 means no state met the minimum duration criterion for that bin 
%
%   The code is written for the 3 classes used here (male / female / asocial)
%   but the LDA, distance and decoding steps are general; only the summary
%   plots in Section 5 hardcode 3 classes -> 3 pairs.
%
% session_labels
%   1 x nSessions cell array of char. One short name per session, used as the
%   x tick labels of the across-session summary plots (hormone state here).
%
% ----------------------------------------------------------------------------
% OUTPUTS
% ----------------------------------------------------------------------------
% projectedData_all  1 x nSessions cell; [nLD x nLabeledBins_s] coordinates of
%                    each labeled bin in LDA space. nLD = min(nClasses-1,nUnits)
% W_all              1 x nSessions cell; [nUnitsKept_s x nLD] discriminant
%                    weights, i.e. each unit's contribution to each LD axis
% behaviorLabels_all 1 x nSessions cell; [nLabeledBins_s x 1] state label of
%                    each column of projectedData_all{s}, in the same order.
%                    Unlabeled (0) bins have already been removed, so this is
%                    the key needed to tie any projected point back to a state
% eigenvalues_all    1 x nSessions cell; [nLD x 1] generalized eigenvalue of
%                    each LD axis, sorted descending. Relative separability of
%                    the axes, not variance explained
% euc_dist           1 x nSessions cell; Euclidean distance between robust class
%                    centroids in LDA space. NOT square: the matrix is grown by
%                    indexing (i,j) for i < j only, so it ends up
%                    [(nClasses-1) x nClasses] with the lower triangle and the
%                    diagonal left as zeros. With the 3 classes used here:
%                    (1,2) = state 1 vs 2, (1,3) = 1 vs 3, (2,3) = 2 vs 3
% mhlnbs_dist        same shape and indexing, Mahalanobis distance (covariance
%                    pooled over the two classes being compared)
% decoding_accuracy  1 x nSessions; mean k-fold cross-validated accuracy
% *_shuf             the same quantities from the single-shuffle control,
%                    empty when run_label_shuffle = 0. projectedData_shuf_all,
%                    behaviorLabels_shuf_all (the shuffled labels themselves,
%                    so the control is reproducible), euc_dist_shuf,
%                    mhlnbs_dist_shuf. Decoding is not shuffled
% lda_units_kept     1 x nSessions cell; row indices into psth_sess{s} of the
%                    units that passed the inclusion criterion
%
% The DISTANCES are descriptive and are computed on all labeled bins, and
% there is a control with labels shuffled, whereas the DECODING ACCURACY is
% cross-validated.
%
% ----------------------------------------------------------------------------
% DEPENDENCIES
% ----------------------------------------------------------------------------
%   MATLAB Statistics and Machine Learning Toolbox
%                               (robustcov, chi2inv, cvpartition,
%                                templateSVM, fitcecoc)
%   myfunc_neuralLDA                   - included in this repository, under utils/
%   myfunc_visualizeLDA_WithEllipses   - included in this repository, under utils/
%   myfunc_LDA_compute_mhlnbs_euc_dist - included in this repository, under utils/
%                                 Note: assumes 2 LD axes (true whenever
%                                 nClasses == 3), so it needs generalizing
%                                 before use with more classes.
%   myfunc_lda_svm_kfold_cv            - included in this repository, under utils/
%   cbrewer                     - colormap helper (MATLAB File Exchange),
%                                 bundled in utils/cbrewer and added to the
%                                 path by this script. Used only to pick the
%                                 three behavioral state colors in Section 0.
%
% MMA, Falkner Lab
% ----------------------------------------------------------------------------

close all
clearvars

%% 0. Configuration
% Random-number seed. Two steps below draw randomly: myfunc_lda_svm_kfold_cv
% calls cvpartition, which assigns TIME BINS to cross-validation folds, and
% myfunc_LDA_compute_mhlnbs_euc_dist calls robustcov, whose MCD estimator draws
% random subsets of observations. Neither subsamples units: every unit passing
% the Section 2 criterion enters the LDA, and the projection is into a fixed
% number of LD axes whatever the input unit count. The seed is set here so a
% run is exactly reproducible; change it, or comment the line out, to draw
% differently. None of the conclusions should depend on the seed.
rng(0,'twister');

% Local directory that outputs from this script are written to (Section 6).
% Set an explicit path to send outputs elsewhere.

% Outputs are written to a demo_output/ folder beside this script, so repeated
% runs do not scatter .mat files into whatever folder MATLAB happens to be in
% (run() changes the working directory to the script's folder, pwd does not).
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir) == 1
    script_dir = pwd;   % running section-by-section from the editor
end

% cbrewer, used below for the colour tables, ships in utils/ next to this
% script, so there is nothing to download or add to the path by hand.
addpath(fullfile(script_dir,'utils','cbrewer'));
save_dir = fullfile(script_dir,'demo_output');
% save_dir = '<path to output folder>';

% Helper functions shipped with this repository. Third-party dependencies
% (cbrewer) are not redistributed and must be on the path separately -- see
% DEPENDENCIES in the header.
addpath(fullfile(fileparts(mfilename('fullpath')),'utils'));

time_bin_res = 0.5;   % s, bin width of psth_sess; documented here

% Unit inclusion criterion.
% Units that are silent (or near-silent) across the LABELED bins carry no
% discriminative information but make S_W singular/near-singular in
% myfunc_neuralLDA. 
filter_low_spike_units = 1;    % 1 - drop near-silent units in the labeled bins; 0 - keep all
min_spikes_for_lda     = 100;  % min total spikes a unit needs across the labeled bins

% Decoding.
k        = 5;   % cross-validation folds

% Label-shuffle control for the LDA projection and the centroid distances.
% Repeats those steps on the SAME neural data with the state labels randomly
% reassigned across time bins, which destroys the relationship between
% activity and state while leaving the number of units, the number of bins and
% the class proportions untouched.
% This is ONE shuffle, shown for illustration.
%
% Decoding is cross-validated, so it already carries its own internal control. 
% Accuracy is measured on bins the classifier never saw
run_label_shuffle = 1;   % 1 - also run and plot the shuffled LDA; 0 - skip

% Plotting.
conf_alpha      = 0.05;   % 1-conf_alpha confidence ellipse, so 95% here
euc_or_mhlnbs   = 1;      % which distance is printed on the figure: 1 - Euclidean; 2 - Mahalanobis

% Whole-session overview (Section 1b), one figure per session. This is a look
% at the data before any reduction, not an analysis step; set to 0 to skip it.
plot_session_overview = 1;    % 1 - draw the overview figures; 0 - skip
overview_smooth_bins  = 10;   % Gaussian smoothing window for display ONLY, in
                              % bins, so 10 bins = 5 s at time_bin_res = 0.5.
                              % Set to 1 for no smoothing. Nothing downstream
                              % of this section sees the smoothed data. Applied
                              % after the per-unit z-score, not before.
overview_clim         = [-2 2];   % color limits on the z-scored PSTH

% Every LDA subplot gets the SAME axis span but keeps its own centre, so clouds
% sitting in different parts of LD space stay comparable in scale without being
% forced onto shared limits by linkaxes.
equalize_lda_axis_spans = 1;    % 1 - apply the fixed spans below; 0 - leave MATLAB autoscaling
lda_x_span = 0.3;               % total width of the x axis (LD1)
lda_y_span = 0.4;               % total height of the y axis (LD2)

% One color per behavioral state, in label order (1,2,3).
num_behav_states = 3;
% What those labels mean. Used in the Section 1b overview title, where each
% name is drawn in its state's color so the label strip needs no legend.
% Rename these for a dataset whose labels encode something else.
state_labels_str = {'Male','Female','Non-social'};
CT    = cell(1,num_behav_states);
CT{1} = cbrewer('seq','Blues',10,'pchip');
CT{2} = cbrewer('seq','RdPu',10,'pchip');
CT{3} = cbrewer('seq','Greens',10,'pchip');
behav_state_colors = zeros(num_behav_states,3);
for i = 1:num_behav_states
    behav_state_colors(i,:) = CT{i}(7,:);
end

%% 1. Load inputs
% Replace this section with however your binned spike counts and behavioral
% labels are stored. The only requirement is that it populates the three
% variables documented above. The commented block shows the layout this study
% used: one row of a per-subject spreadsheet per recording session, each row
% pointing at that session's sorted units and scored behavior epochs.

% root        = '<path to data>';
% subject_dir = fullfile(root,'<subject folder>');
% temp        = load(fullfile(subject_dir,'sessionwise_psth_and_labels.mat'));
% psth_sess         = temp.psth_sess;
% behav_labels_sess = temp.behav_labels_sess;
% session_labels    = temp.session_labels;

% DEMO DATA. Runs out of the box on the small dataset shipped in demo_data/
% (two sessions of one subject). Delete or comment
% out this block and uncomment the one above to run on your own data.
script_dir = fileparts(mfilename('fullpath'));
temp = load(fullfile(script_dir,'demo_data','demo_psth_behavlabels.mat'));
psth_sess         = temp.psth_sess;
behav_labels_sess = temp.behav_labels_sess;
session_labels    = temp.session_labels;
clear temp

if exist('psth_sess','var') == 0
    error('Supply psth_sess, behav_labels_sess and session_labels in Section 1.');
end

n_sessions = numel(psth_sess);

%% 1b. Whole-session overview: population PSTH and behavioral labels
% Everything that goes into the LDA, before any of it is reduced: each unit's
% activity across the whole session on top, and the behavioral label of every
% time bin underneath on a shared time axis. 
%
% Two things here are display-only and do not touch the analysis: the Gaussian
% smoothing, and the z-scoring. The LDA in Section 2 reads psth_sess directly.
if plot_session_overview == 1

    % Diverging map running blue -> black -> red, with BLACK at zero rather
    % than white. 
    n_lev   = 64;
    lev     = linspace(-1,1,n_lev)';
    CT_psth = zeros(n_lev,3);
    CT_psth(lev < 0, 3) = -lev(lev < 0);    % blue limb
    CT_psth(lev > 0, 1) =  lev(lev > 0);    % red limb

    for s = 1:n_sessions

        X   = psth_sess{s};
        lab = behav_labels_sess{s};
        lab = lab(:);
        n_bins = size(X,2);

        % Counts -> rate, z-scored per unit across the whole session so that
        % units with very different firing rates share a scale, and only then
        % smoothed along time. 
        R  = X / time_bin_res;
        sd = std(R,0,2);
        sd(sd == 0) = 1;              % a silent unit becomes a row of zeros, not NaN
        Rz = (R - mean(R,2)) ./ sd;
        if overview_smooth_bins > 1
            Rz = smoothdata(Rz,2,'gaussian',overview_smooth_bins);
        end

        % Unit order. Units are grouped by the state their mean z-scored rate
        % is highest in, and ordered within each group by how strong that
        % preference is.
        %
        % This is a display choice and nothing downstream depends on it.
        mean_by_state = nan(size(X,1), num_behav_states);
        for st = 1:num_behav_states
            if any(lab == st)
                mean_by_state(:,st) = mean(Rz(:, lab == st), 2);
            end
        end
        [pref_strength, pref_state] = max(mean_by_state, [], 2);

        sort_index  = zeros(size(X,1),1);
        group_edges = zeros(num_behav_states,1);
        filled = 0;
        for st = 1:num_behav_states
            idx = find(pref_state == st);
            [~,o] = sort(pref_strength(idx),'descend');
            sort_index(filled + (1:numel(idx))) = idx(o);
            filled = filled + numel(idx);
            group_edges(st) = filled;
        end

        % One tick per minute of session time. Bin 1 starts at the behavioral
        % start, so the axis begins at 0.
        bins_per_min = 60 / time_bin_res;
        tick_bins    = 0:bins_per_min:n_bins;

        figure();
        ax_ov    = gobjects(1,2);
        ax_ov(1) = subplot(4,1,[1 2 3]);
        imagesc(Rz(sort_index,:));
        colormap(gca, CT_psth);
        clim(overview_clim);
        hold on
        % Dividers between the preference groups. 
        for g = 1:numel(group_edges)-1
            plot([0.5 n_bins+0.5], (group_edges(g)+0.5)*[1 1], 'w--', 'LineWidth', 1);
        end
        box off
        xticks(tick_bins);
        xticklabels(tick_bins/bins_per_min);
        xlim([0.5 n_bins+0.5]);
        ylabel('PSTH (z)');
        % Colorbar placed outside the axes
        pos_psth = get(ax_ov(1),'Position');
        colorbar(ax_ov(1));
        set(ax_ov(1),'Position',pos_psth);
        set(gca,'fontsize',12);

        ax_ov(2) = subplot(4,1,4);
        hold on
        for st = 1:num_behav_states
            inb    = [false; lab == st; false];
            starts = find(diff(inb) ==  1);
            stops  = find(diff(inb) == -1) - 1;
            for e = 1:numel(starts)
                patch([starts(e)-0.5, starts(e)-0.5, stops(e)+0.5, stops(e)+0.5], ...
                      [0 1 1 0], behav_state_colors(st,:), 'EdgeColor','none');
            end
        end
        box off
        ylim([0 1]);
        yticks([]);
        xticks(tick_bins);
        xticklabels(tick_bins/bins_per_min);
        xlim([0.5 n_bins+0.5]);
        xlabel('Time wrt. behav (min)');
        ylabel('State');
        % Colors are behav_state_colors in label order (1,2,3). Unlabeled bins
        % are simply gaps: Section 2 drops them rather than treating them as a
        % fourth state. 
        set(gca,'fontsize',12);

        % Shared time axis: the two panels pan and zoom together, and both are
        % set to the same limits above.
        linkaxes(ax_ov,'x');

        name_parts = cell(1,num_behav_states);
        for st = 1:num_behav_states
            cc = behav_state_colors(st,:);
            name_parts{st} = sprintf('\\color[rgb]{%.3f,%.3f,%.3f}%d - %s', ...
                cc(1), cc(2), cc(3), st, state_labels_str{st});
        end
        name_str = strjoin(name_parts, '\\color[rgb]{0,0,0}    ');
        sgtitle({sprintf('%s', ...
            session_labels{s}), name_str});
        set(gcf,'Position',[100 500 1600 800]);
    end
end

projectedData_all   = cell(1,n_sessions);
behaviorLabels_all  = cell(1,n_sessions);
W_all               = cell(1,n_sessions);
eigenvalues_all     = cell(1,n_sessions);
lda_units_kept      = cell(1,n_sessions);
mhlnbs_dist         = cell(1,n_sessions);
euc_dist            = cell(1,n_sessions);
decoding_accuracy   = zeros(1,n_sessions);

% Label-shuffle control, filled only when run_label_shuffle = 1.
projectedData_shuf_all  = cell(1,n_sessions);
behaviorLabels_shuf_all = cell(1,n_sessions);
mhlnbs_dist_shuf        = cell(1,n_sessions);
euc_dist_shuf           = cell(1,n_sessions);

% One row per session, column 1 actual and column 2 shuffled.
axx = gobjects(n_sessions,2);

%% 2-4. Per session: LDA, centroid distances, cross-validated decoding
for s = 1:n_sessions

    %% 2. Assemble the labeled data matrix
    % Classes are the behavioral states, observations are time bins, features
    % are units. Unlabeled bins are removed first: they are not a fourth class

    neuralActivity = psth_sess{s};
    behaviorLabels = behav_labels_sess{s};
    behaviorLabels = behaviorLabels(:);

    noLabelIdx = find(behaviorLabels == 0);
    behaviorLabels(noLabelIdx)   = [];
    neuralActivity(:,noLabelIdx) = [];

    % Drop units that are silent/near-silent across the labeled bins - see the
    % note in Section 0 
    if filter_low_spike_units == 1
        % Count spikes from the RAW psth, so the criterion is in interpretable
        % units (total spikes) 
        psth_labeled = psth_sess{s};
        psth_labeled(:,noLabelIdx) = [];
        spike_counts_labeled = sum(psth_labeled,2);

        keep_units = find(spike_counts_labeled >= min_spikes_for_lda);
        num_silent = sum(spike_counts_labeled == 0);

        fprintf('s=%d: %d/%d units kept (%d silent, %d with <%d spikes) across %d labeled bins\n',...
            s,length(keep_units),length(spike_counts_labeled),num_silent,...
            length(spike_counts_labeled)-length(keep_units),min_spikes_for_lda,...
            size(neuralActivity,2));

        neuralActivity    = neuralActivity(keep_units,:);
        lda_units_kept{s} = keep_units;
    else
        lda_units_kept{s} = (1:size(neuralActivity,1))';
    end

    %% 3. LDA and distances between class clouds
    % myfunc_neuralLDA solves eig(S_B,S_W) and returns the top
    % min(nClasses-1,nUnits) discriminants, so with 3 states the projection is
    % 2D (LD1,LD2) and can be plotted directly.
    %
    % Class centroids and covariances are estimated with robustcov
    % ('OutlierFraction',0.1, minimum covariance determinant), not with
    % mean/cov. This matters: the bin counts have long tails, and a handful of
    % high-firing bins is enough to drag an arithmetic centroid and inflate the
    % distances.
    %
    % myfunc_visualizeLDA_WithEllipses both draws the panel and returns the
    % distances. myfunc_LDA_compute_mhlnbs_euc_dist (also in utils/) is the
    % headless equivalent - identical distance math, no figure

    [projectedData, W, eigenvalues] = myfunc_neuralLDA(neuralActivity, behaviorLabels);

    projectedData_all{s}  = projectedData;
    behaviorLabels_all{s} = behaviorLabels;
    W_all{s}              = W;
    eigenvalues_all{s}    = eigenvalues;

    % One row per session; actual on the left, shuffled control on the right.
    figure(100);
    axx(s,1) = subplot(n_sessions,2,(s-1)*2 + 1);
    [mhlnbs_dist{s}, euc_dist{s}] = myfunc_visualizeLDA_WithEllipses(projectedData, ...
        behaviorLabels, conf_alpha, behav_state_colors, euc_or_mhlnbs);
    % Column heading on the top row only, with the session name under it.
    if s == 1
        title({'Actual', session_labels{s}});
    else
        title(session_labels{s});
    end
    set(gca,'fontsize',12);

    %% 4. Cross-validated decoding of behavioral state
    % The LDA is refit inside every fold on the training bins only, then the
    % held-out bins are projected with those training weights and classified.

    decoding_accuracy(s) = myfunc_lda_svm_kfold_cv(k, neuralActivity, behaviorLabels);

    %% 4b. The same session with the state labels shuffled
    % Identical neural data and identical LDA; only the labels move. Bins are
    % permuted as a block, so each state keeps exactly the number of bins it
    % had and the classes stay as unbalanced as they really are -- the control
    % removes the activity-state relationship and nothing else. One shuffle,
    % for illustration;
    if run_label_shuffle == 1

        behaviorLabels_shuf = behaviorLabels(randperm(numel(behaviorLabels)));

        [projectedData_shuf, ~, ~] = myfunc_neuralLDA(neuralActivity, behaviorLabels_shuf);

        projectedData_shuf_all{s}  = projectedData_shuf;
        behaviorLabels_shuf_all{s} = behaviorLabels_shuf;

        axx(s,2) = subplot(n_sessions,2,(s-1)*2 + 2);
        [mhlnbs_dist_shuf{s}, euc_dist_shuf{s}] = myfunc_visualizeLDA_WithEllipses( ...
            projectedData_shuf, behaviorLabels_shuf, conf_alpha, ...
            behav_state_colors, euc_or_mhlnbs);
        if s == 1
            title({'Shuffled', session_labels{s}});
        else
            title(session_labels{s});
        end
        set(gca,'fontsize',12);

        fprintf('s=%d: mean pairwise distance %.4f actual vs %.4f shuffled\n', s, ...
            mean([euc_dist{s}(1,2) euc_dist{s}(1,3) euc_dist{s}(2,3)]), ...
            mean([euc_dist_shuf{s}(1,2) euc_dist_shuf{s}(1,3) euc_dist_shuf{s}(2,3)]));
    end
end

if run_label_shuffle == 1
    figure(100);
    set(gcf,'Position',[150 150 900 450*n_sessions]);
end

%% 5. Across-session summaries
% Equalize the x/y SPANS across the LDA subplots while letting each keep its
% own centre. Each panel is centred on the mean of the per-class medians

figure(100);
if equalize_lda_axis_spans == 1
    for s = 1:n_sessions
        for col = 1:size(axx,2)
            if isgraphics(axx(s,col)) == 0
                continue
            end
            if col == 1
                pd = projectedData_all{s};
                bl = behaviorLabels_all{s};
            else
                pd = projectedData_shuf_all{s};
                bl = behaviorLabels_shuf_all{s};
            end
            if isempty(pd) == 1
                continue
            end
            u = unique(bl);
            class_med = zeros(2,length(u));
            for i = 1:length(u)
                class_med(:,i) = median(pd(1:2, bl == u(i)), 2);
            end
            ctr = mean(class_med,2);
            xlim(axx(s,col), ctr(1) + [-lda_x_span/2, lda_x_span/2]);
            ylim(axx(s,col), ctr(2) + [-lda_y_span/2, lda_y_span/2]);
        end
    end
end

% Decoding accuracy across sessions. No shuffled control here: the accuracy is
% already cross-validated, so it is measured on bins the classifier never saw.
figure();
plot(1:n_sessions, decoding_accuracy*100, 'ko-', 'LineWidth',1.5);
box off
xticks(1:n_sessions);
xticklabels(session_labels);
xlim([0.5 n_sessions+0.5]);
ylabel('Decoding accuracy (%)');
set(gca,'fontsize',12);
set(gcf,'Position',[200 200 600 600]);

% Pairwise and mean centroid distances across sessions.
% Euclidean only. Mahalanobis distances are still computed per session and go
% into the saved struct as mhlnbs_dist, a full [(nClasses-1) x nClasses] matrix
% per session
pairwise_euc_dist = zeros(3,n_sessions);
for s = 1:n_sessions
    pairwise_euc_dist(:,s) = [euc_dist{s}(1,2); euc_dist{s}(1,3); euc_dist{s}(2,3)];
end
mean_euc_dist = mean(pairwise_euc_dist,1);

pairwise_dist_clr      = zeros(3,3);
pairwise_dist_clr(1,:) = [0.2 0.2 0.7];
pairwise_dist_clr(2,:) = behav_state_colors(1,:);
pairwise_dist_clr(3,:) = behav_state_colors(2,:);

pairwise_dist_names = {'Male-Female','Male-Nonsocial','Female-Nonsocial','Mean'};

% Shuffled distances overlaid on the same axes: grey shades for the pairs,
% black for their mean, dashed throughout so the shuffled mean stays apart
% from the actual mean, which is also black. These are one shuffle, for a
% null band, repeat the shuffle n times (n = 250, say) and plot the spread
if run_label_shuffle == 1
    pairwise_euc_dist_shuf = zeros(3,n_sessions);
    for s = 1:n_sessions
        pairwise_euc_dist_shuf(:,s) = [euc_dist_shuf{s}(1,2); ...
                                       euc_dist_shuf{s}(1,3); ...
                                       euc_dist_shuf{s}(2,3)];
    end
    mean_euc_dist_shuf = mean(pairwise_euc_dist_shuf,1);

    pairwise_dist_clr_shuf      = zeros(3,3);
    pairwise_dist_clr_shuf(1,:) = [0.75 0.75 0.75];
    pairwise_dist_clr_shuf(2,:) = [0.55 0.55 0.55];
    pairwise_dist_clr_shuf(3,:) = [0.35 0.35 0.35];
end

figure();
for i = 1:3
    plot(1:n_sessions, pairwise_euc_dist(i,:), 'o-', ...
        'color',pairwise_dist_clr(i,:), 'LineWidth',1.5);
    hold on
end
plot(1:n_sessions, mean_euc_dist, 'ko-', 'LineWidth',1.5);

dist_legend_names = pairwise_dist_names;
if run_label_shuffle == 1
    for i = 1:3
        plot(1:n_sessions, pairwise_euc_dist_shuf(i,:), 'o--', ...
            'color',pairwise_dist_clr_shuf(i,:), 'LineWidth',1.5);
    end
    plot(1:n_sessions, mean_euc_dist_shuf, 'ko--', 'LineWidth',1.5);
    % Legend entries must follow the plotting order above: the four actual
    % lines, then the four shuffled ones.
    dist_legend_names = [pairwise_dist_names, ...
        cellfun(@(nm) [nm ' (shuffled)'], pairwise_dist_names, ...
        'UniformOutput', false)];
end

box off
xticks(1:n_sessions);
xticklabels(session_labels);
xlim([0.5 n_sessions+0.5]);
% Outside the axes: with eight lines the legend is large enough that 'best'
% still lands on top of the data.
legend(dist_legend_names,'Location','eastoutside','Box','off');
ylabel('Pairwise Euclidean distance');
set(gca,'fontsize',12);
set(gcf,'Position',[200 200 900 600]);

%% 6. Save
save_output = 1;%flip to 0 to skip writing outputs to disk

if save_output == 1
    lda_struct = struct;
    lda_struct.session_labels          = session_labels;
    lda_struct.time_bin_res            = time_bin_res;
    lda_struct.min_spikes_for_lda      = min_spikes_for_lda;
    lda_struct.filter_low_spike_units  = filter_low_spike_units;
    lda_struct.lda_units_kept          = lda_units_kept;
    lda_struct.projectedData           = projectedData_all;
    lda_struct.behaviorLabels          = behaviorLabels_all;
    lda_struct.W                       = W_all;
    lda_struct.eigenvalues             = eigenvalues_all;
    lda_struct.mhlnbs_dist             = mhlnbs_dist;
    lda_struct.euc_dist                = euc_dist;
    lda_struct.decoding_accuracy       = decoding_accuracy;
    lda_struct.k_folds                 = k;

    lda_struct.run_label_shuffle          = run_label_shuffle;
    lda_struct.projectedData_shuf         = projectedData_shuf_all;
    lda_struct.behaviorLabels_shuf        = behaviorLabels_shuf_all;
    lda_struct.mhlnbs_dist_shuf           = mhlnbs_dist_shuf;
    lda_struct.euc_dist_shuf              = euc_dist_shuf;

    if exist(save_dir,'dir') == 0
        mkdir(save_dir);
    end

    file_to_save = fullfile(save_dir,'LDA_struct.mat');
    save(file_to_save,'lda_struct');
    fprintf('LDA struct saved to %s\n',file_to_save);
end
