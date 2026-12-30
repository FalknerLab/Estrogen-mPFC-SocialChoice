% Effective_dimensionality_bootstrap_template.m
%
% Estimate the effective dimensionality of population activity -- the
% participation ratio (PR) of the PCA eigenvalue spectrum, normalized by the
% number of units (PR/N) -- for each recording session, and compare sessions
% against each other.
%
% PR/N is computed separately within each behavioral state. Optionally, 
% PR/N is also computed for the whole population, pooling all labeled
% bins regardless of state
%
% Because PR depends on how many units enter the PCA (and not linear, so normalization doesn't take care)
% every session is reduced to the SAME number of units before the spectrum is computed, by repeatedly
% drawing a random subset without replacement.
%
% ----------------------------------------------------------------------------
% INPUTS
% ----------------------------------------------------------------------------
%
% psth_sess
%   1 x nSessions cell array. Each cell is an [nUnits_s x nBins_s] matrix of
%   RAW SPIKE COUNTS: unit x time bin, one recording session per cell.
%     - bin width is time_bin_res (see Section 0)
%     - counts, not rates and not z-scored. pca() centers each column itself.
%     - nUnits_s may differ across sessions (different units are recorded on
%       different days). nBins_s may differ too.
%
% behav_labels_sess
%   1 x nSessions cell array. Each cell is an [nBins_s x 1] (or 1 x nBins_s)
%   vector of integer behavioral state labels, one per bin of psth_sess{s}:
%       0 = no label assigned  -> dropped in Section 2, NOT a state
%       1 = behavioral state 1 (M) \
%       2 = behavioral state 2 (F)  > the states analyzed separately
%       3 = behavioral state 3 (NS)/
%   0 means no state met the minimum duration criterion for that bin
%
% session_labels
%   1 x nSessions cell array of char. One short name per session, used as the
%   x tick labels of the across-session summary plots (hormone state here).
%
% ----------------------------------------------------------------------------
% OUTPUTS
% ----------------------------------------------------------------------------
% n_subsample      scalar; number of units every session was reduced to
% PR_m             [nSessions x nStates] per-state PR/N, mean over draws
% PR_m_draws       [nSessions x nStates x nBootstrap] PR/N from every single
%                  draw, kept so the distribution can be replotted or
%                  resummarised without rerunning the bootstrap. This is what
%                  the per-state figure shows; PR_m and PR_m_ci are summaries
%                  of it
% PR_m_ci          [nSessions x nStates x 2]  2.5 / 97.5 percentile across
%                                       draws, last dim = [lower, upper]
% pr_norm          [nSessions x 1]      whole-population PR/N, mean over draws
% pr_norm_ci       [nSessions x 2]      percentile interval (both NaN unless
%                                       compute_population_pr == 1)
% num_units_per_session  [1 x nSessions] units available before subsampling
% n_bins_per_state [nSessions x nStates] labeled bins entering each per-state
%                                       spectrum -- the n behind every PR_m
%                                       entry. A state with few bins yields a
%                                       noisier and upward-biased PR, so check
%                                       this before comparing states
% AR               [nSessions x nStates] anisotropy ratio lambda1/lambda2, mean
%                                       over draws. All NaN unless
%                                       compute_anisotropy == 1
% AR_ci            [nSessions x nStates x 2] 2.5 / 97.5 percentile across draws
%
% ----------------------------------------------------------------------------
% DEPENDENCIES
% ----------------------------------------------------------------------------
%   MATLAB Statistics and Machine Learning Toolbox
%                               (pca, datasample, prctile)
%   cbrewer                     - colormap helper (MATLAB File Exchange),
%                                 bundled in utils/cbrewer and added to the
%                                 path by this script. Nothing to install.
%
% MMA, Falkner Lab
% ----------------------------------------------------------------------------

close all
clearvars

%% 0. Configuration
% Random-number seed. Section 3 calls datasample to draw random subsets of
% UNITS, without replacement, once per bootstrap iteration. The seed is set 
% here so a run is exactly reproducible -- rerunning it reproduces the PR/N 
% values and confidence intervals reported for the demo data. Comment the line
% out, to draw differently; none of the conclusions should depend on the seed.
rng(0,'twister');

% Local directory that outputs from this script are written to (Section 5).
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

time_bin_res = 0.5;   % s, bin width of psth_sess; documented here, not applied

% Resampling.
n_bootstrap = 250;      % number of resampling draws per session

% Subsample WITHOUT replacement: sampling with replacement duplicates units, and
% duplicate rows are perfectly correlated, which inflates the leading
% eigenvalues and biases PR downward.
%
% At a fraction (<1) of the minimum: taking the full minimum would mean the
% lowest-yield session draws the identical unit set on every iteration, so its
% interval collapses to zero while every other session still has spread. The
% headroom gives every session a genuinely different subset each draw.
subsample_frac = 0.85;

% Optional extra metrics. Per-state PR/N is always computed; these are not.
compute_population_pr = 0;   % 1 - also compute PR/N over all labeled bins pooled
                             %     across states; 0 - per-state only
compute_anisotropy    = 0;   % 1 - also compute per-state eig1/eig2; 0 - skip

% Explanatory figure: the eigenvalue spectrum behind PR, for one example draw.
% PR is a summary of the SHAPE of this spectrum, so plotting it shows directly
% what a high or low PR/N is describing. Costs nothing - the spectrum is
% already computed on every draw and this just keeps one of them.
plot_eigenspectrum   = 1;    % 1 - draw the example spectrum figure; 0 - skip
eigenspectrum_draw   = 1;    % which bootstrap draw to keep and show
eigenspectrum_n_show = 30;   % how many leading components to plot

% One color per behavioral state, in label order (1,2,3).
num_behav_states = 3;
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
% variables documented above.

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

%% 2. Strip unlabeled bins and fix the common unit count
% Unlabeled bins are dropped first so that the whole-population spectrum and
% the per-state spectra are computed over the same set of bins.

activity_sess = cell(1,n_sessions);
labels_sess   = cell(1,n_sessions);
num_units_per_session = zeros(1,n_sessions);

for s = 1:n_sessions
    neuralActivity = psth_sess{s};
    behaviorLabels = behav_labels_sess{s};
    behaviorLabels = behaviorLabels(:);

    noLabelIdx = find(behaviorLabels == 0);
    behaviorLabels(noLabelIdx)   = [];
    neuralActivity(:,noLabelIdx) = [];

    activity_sess{s} = neuralActivity;
    labels_sess{s}   = behaviorLabels;
    num_units_per_session(s) = size(neuralActivity,1);
end

% Labeled bins contributing to each per-state spectrum. This is the n behind
% every PR_m entry: a state with few bins gives a noisier, upward-biased PR,
% so it is reported alongside the estimates rather than left implicit.
n_bins_per_state = zeros(n_sessions,num_behav_states);
for s = 1:n_sessions
    for st = 1:num_behav_states
        n_bins_per_state(s,st) = sum(labels_sess{s} == st);
    end
end

% One unit count for every session. PR is bounded by the number of units
% entering the PCA, so comparing PR/N across sessions recorded with different
% yields is only meaningful once N is held fixed. The ceiling is set by the
% session with the least yielf
n_subsample = floor(subsample_frac * min(num_units_per_session));

fprintf('Subsampling to %d units (%.0f%% of min %d across %d sessions), %d draws, no replacement\n', ...
    n_subsample, subsample_frac*100, min(num_units_per_session), n_sessions, n_bootstrap);

if n_subsample < 30
    warning('Poor yield: n_subsample = %d < 30 - PR/N is biased upward at small N', n_subsample);
end

%% 3. Bootstrap PR/N over random unit subsets
% For each draw: take n_subsample distinct units, run PCA on the bins x units
% matrix, and turn the eigenvalue spectrum into a participation ratio
%
%     PR = (sum lambda)^2 / sum(lambda^2)
%
% PR is the number of dimensions needed to capture the variance if it were
% spread evenly: it equals N for an isotropic spectrum and 1 when a single
% component carries everything. Dividing by N puts it on a 0-1 scale so that
% sessions and states are comparable.

pr_norm    = nan(n_sessions,1);
pr_norm_ci = nan(n_sessions,2);
PR_m       = nan(n_sessions,num_behav_states);
PR_m_ci    = nan(n_sessions,num_behav_states,2);
PR_m_draws = nan(n_sessions,num_behav_states,n_bootstrap);

% Eigenvalue spectrum of one example draw, for the explanatory figure.
eig_example = cell(n_sessions,num_behav_states);
AR         = nan(n_sessions,num_behav_states);
AR_ci      = nan(n_sessions,num_behav_states,2);
AR_draws   = nan(n_sessions,num_behav_states,n_bootstrap);

for s = 1:n_sessions

    neuralActivity = activity_sess{s};
    behaviorLabels = labels_sess{s};

    fprintf('  Session %d/%d (%s) - %d units available, %d labeled bins\n', ...
        s, n_sessions, session_labels{s}, size(neuralActivity,1), size(neuralActivity,2));

    pr_iter   = nan(n_bootstrap,1);
    PR_m_iter = nan(n_bootstrap,num_behav_states);
    AR_iter   = nan(n_bootstrap,num_behav_states);

    for b = 1:n_bootstrap

        % n_subsample DISTINCT units - no duplicate rows
        sub_idx   = datasample(1:size(neuralActivity,1), n_subsample, 'Replace', false);
        neuro_sub = neuralActivity(sub_idx,:);

        % Whole population, all labeled bins pooled across states. pca expects
        % observations x variables, hence the transpose.
        if compute_population_pr == 1
            [~,~,latent_b] = pca(neuro_sub');
            pr_iter(b) = (sum(latent_b)^2 / sum(latent_b.^2)) / n_subsample;
        end

        % Per state, on the SAME unit subset so that across-state differences
        % cannot come from which units were drawn.
        for st = 1:num_behav_states
            X_s = neuro_sub(:, behaviorLabels == st);
            if size(X_s,2) < 2
                continue
            end
            [~,~,lat_s] = pca(X_s');

            % Drop numerically-zero eigenvalues. With fewer bins than units the
            % covariance is rank-deficient and pca returns a tail of ~1e-16
            % values; leaving them in would inflate sum(lambda) relative to
            % sum(lambda^2) and push PR up spuriously.
            lat_s = lat_s(lat_s > 1e-10);
            if isempty(lat_s) == 1
                continue
            end

            PR_m_iter(b,st) = (sum(lat_s)^2 / sum(lat_s.^2)) / n_subsample;

            % Keep one draw's spectrum for the explanatory figure. These are
            % the same numbers the line above reduces to a single value.
            if plot_eigenspectrum == 1 && b == eigenspectrum_draw
                eig_example{s,st} = lat_s;
            end

            if compute_anisotropy == 1 && length(lat_s) >= 2
                AR_iter(b,st) = lat_s(1) / lat_s(2);
            end
        end
    end

    if compute_population_pr == 1
        pr_norm(s)      = mean(pr_iter,'omitnan');
        pr_norm_ci(s,:) = prctile(pr_iter,[2.5 97.5]);
    end
    % Every draw is kept, not just the summary: the per-state figure plots the
    % whole distribution, and the mean and the percentile interval are
    % different summaries of these same numbers.
    PR_m_draws(s,:,:) = PR_m_iter';
    if compute_anisotropy == 1
        AR_draws(s,:,:) = AR_iter';
    end

    for st = 1:num_behav_states
        PR_m(s,st)     = mean(PR_m_iter(:,st),'omitnan');
        PR_m_ci(s,st,:) = prctile(PR_m_iter(:,st),[2.5 97.5]);
        if compute_anisotropy == 1
            AR(s,st)     = mean(AR_iter(:,st),'omitnan');
            AR_ci(s,st,:) = prctile(AR_iter(:,st),[2.5 97.5]);
        end
    end
end

%% 4. Across-session summaries
% Whole-population PR/N, pooling all labeled bins.

if compute_population_pr == 1
    figure();
    errorbar(1:n_sessions, pr_norm, ...
        pr_norm - pr_norm_ci(:,1), pr_norm_ci(:,2) - pr_norm, ...
        'ko-','LineWidth',1.5,'MarkerFaceColor','k');
    box off
    xticks(1:n_sessions);
    xticklabels(session_labels);
    xlim([0.5 n_sessions+0.5]);
    ylabel('PR / N');
    title(sprintf('Population dimensionality (n = %d units, %d draws)', n_subsample, n_bootstrap));
    set(gca,'fontsize',12);
    set(gcf,'Position',[200 200 600 600]);
end

% Per-state PR/N: one subplot per behavioral state, each showing every
% bootstrap draw as a point, with a box over it marking the median and the
% quartiles.
% Read the MEDIANS across sessions, not the widths. Every session is drawn
% down to the same n_subsample, so a session that has barely more units than
% that is sampled with little room to vary and its draws overlap heavily,
% while a session with many more units gives more nearly independent draws and
% a visibly wider cloud. Sampling without replacement scales the variance by
% roughly (1 - n_subsample/N_units), which differs between sessions whenever
% their unit counts do. Part of any difference in spread between two sessions
% is therefore a property of the sampling design rather than of the neural
% activity, and the two cannot be separated by eye. The medians do not carry
% this problem: both are estimates at the same unit count.
box_half = 0.22;   % half-width of the quartile box, in x units
jit_half = 0.12;   % half-width of the horizontal jitter on the points

if compute_anisotropy == 1
    metrics_draws = {PR_m_draws, AR_draws};
    metrics_ylbl  = {'PR / N','eig1 / eig2'};
    metrics_ttl   = {'Per-state dimensionality','Per-state anisotropy'};
else
    metrics_draws = {PR_m_draws};
    metrics_ylbl  = {'PR / N'};
    metrics_ttl   = {'Per-state dimensionality'};
end

for m = 1:length(metrics_draws)

    D = metrics_draws{m};

    % One y range for all three states, padded slightly.
    y_all = D(:);
    y_all = y_all(isfinite(y_all));
    if isempty(y_all) == 1
        continue
    end
    y_pad = 0.05 * max(range(y_all), eps);
    y_lim = [min(y_all) - y_pad, max(y_all) + y_pad];

    f = figure();

    for st = 1:num_behav_states
        subplot(1,num_behav_states,st);
        hold on
        for s = 1:n_sessions

            d = squeeze(D(s,st,:));
            d = d(isfinite(d));
            if isempty(d) == 1
                continue
            end

            % Draws, jittered horizontally so overlapping points stay visible.
            % The jitter is cosmetic and carries no information.
            scatter(s + jit_half*2*(rand(numel(d),1) - 0.5), d, 10, ...
                behav_state_colors(st,:), 'filled', ...
                'MarkerFaceAlpha', 0.25, 'MarkerEdgeColor', 'none');

            % Median and quartiles, drawn as an open box so the points below
            % stay visible.
            q = prctile(d,[25 50 75]);
            patch([s-box_half s+box_half s+box_half s-box_half], ...
                  [q(1) q(1) q(3) q(3)], [0 0 0], ...
                  'FaceColor','none', 'EdgeColor','k', 'LineWidth',1.2);
            plot([s-box_half s+box_half], [q(2) q(2)], 'k-', 'LineWidth',2);
        end
        box off
        xticks(1:n_sessions);
        xticklabels(session_labels);
        xlim([0.5 n_sessions+0.5]);
        ylim(y_lim);
        title(state_labels_str{st});
        if st == 1
            ylabel(metrics_ylbl{m});
        end
        set(gca,'fontsize',11);
    end

    sgtitle(sprintf('%s - n = %d units, %d draws', ...
        metrics_ttl{m}, n_subsample, n_bootstrap),'FontSize',12,'FontWeight','bold');
    f.Position = [100 200 350*num_behav_states 480];
end

% What PR is measuring, on one example draw for visualization only.
%
% PR = (sum lambda)^2 / sum(lambda^2) asks how many components carry
% comparable amounts of variance. Normalising each spectrum by its own total
% makes the sessions comparable, and then the only thing separating them is
% shape: a spectrum whose leading components takes a large share and whose tail
% falls away quickly gives a low PR, while one spread evenly across components
% gives a high PR. The dashed line is a perfectly flat spectrum, every
% component carrying 1/n_subsample of the variance, which is the PR/N = 1 case
% that cannot be exceeded.

if plot_eigenspectrum == 1

    f = figure();
    n_show = min(eigenspectrum_n_show, n_subsample);
    ax_eig = gobjects(1,num_behav_states);

    for st = 1:num_behav_states
        ax_eig(st) = subplot(1,num_behav_states,st);
        hold on

        % Each session's spectrum as a fraction of its own total variance
        spec = nan(n_sessions,n_show);
        leg  = cell(1,n_sessions);
        for s = 1:n_sessions
            lat = eig_example{s,st};
            if isempty(lat) == 1
                leg{s} = session_labels{s};
                continue
            end
            lat_frac = lat / sum(lat);
            take = min(n_show, numel(lat_frac));
            spec(s,1:take) = lat_frac(1:take);
            leg{s} = sprintf('%s (PR/N = %.3f)', session_labels{s}, ...
                PR_m_draws(s,st,eigenspectrum_draw));
        end

        % Shades of the state's own color: the state stays identifiable across
        % the three panels, and sessions darken in order. 
        bar_group_width = 0.9;                   % of one component's slot
        w_bar = bar_group_width / n_sessions;    % width of one session's bar
        hb = gobjects(1,n_sessions);
        for s = 1:n_sessions
            x_off = (s - (n_sessions+1)/2) * w_bar;
            hb(s) = bar((1:n_show) + x_off, spec(s,:), w_bar, ...
                'FaceColor', behav_state_colors(st,:) * ...
                             (1 - 0.45*(s-1)/max(n_sessions-1,1)), ...
                'EdgeColor','none');
        end

        yline(1/n_subsample, 'k--', 'LineWidth', 1);

        box off
        xlim([0.5 n_show+0.5]);
        xlabel('Component');
        if st == 1
            ylabel('Fraction of variance');
        end
        title(state_labels_str{st});
        legend(leg,'Location','northeast','Box','off','FontSize',8);
        set(gca,'fontsize',11);
    end

    % One y range across the panels, so the steepness of the drop can be
    % compared between states and not just between sessions.
    linkaxes(ax_eig,'y');
    ylim(ax_eig(1), [0 max(cellfun(@(v) max(v/sum(v)), ...
        eig_example(~cellfun(@isempty, eig_example(:))))) * 1.08]);

    sgtitle(sprintf(['Eigenvalue spectrum behind PR - draw %d of %d, ' ...
        'n = %d units\nDashed line: flat spectrum (PR/N = 1)'], ...
        eigenspectrum_draw, n_bootstrap, n_subsample), ...
        'FontSize',12,'FontWeight','bold');
    f.Position = [120 160 350*num_behav_states 480];
end

%% 5. Save
save_output = 1;%flip to 0 to skip writing outputs to disk

if save_output == 1
    manifold_boot = struct;
    manifold_boot.session_labels        = session_labels;
    manifold_boot.state_labels          = state_labels_str;
    manifold_boot.time_bin_res          = time_bin_res;
    manifold_boot.n_bootstrap           = n_bootstrap;
    manifold_boot.subsample_frac        = subsample_frac;
    manifold_boot.n_subsample           = n_subsample;
    manifold_boot.with_replacement      = false;
    manifold_boot.num_units_per_session = num_units_per_session;
    manifold_boot.n_bins_per_state      = n_bins_per_state;
    manifold_boot.PR_m                  = PR_m;
    manifold_boot.PR_m_draws            = PR_m_draws;
    manifold_boot.eig_example           = eig_example;
    manifold_boot.eigenspectrum_draw    = eigenspectrum_draw;
    manifold_boot.PR_m_ci               = PR_m_ci;
    manifold_boot.compute_population_pr = compute_population_pr;
    manifold_boot.pr_norm               = pr_norm;
    manifold_boot.pr_norm_ci            = pr_norm_ci;
    manifold_boot.compute_anisotropy    = compute_anisotropy;
    manifold_boot.AR                    = AR;
    manifold_boot.AR_draws              = AR_draws;
    manifold_boot.AR_ci                 = AR_ci;

    if exist(save_dir,'dir') == 0
        mkdir(save_dir);
    end

    file_to_save = fullfile(save_dir,'Manifold_dimensionality_struct.mat');
    save(file_to_save,'manifold_boot');
    fprintf('Manifold dimensionality struct saved to %s\n',file_to_save);
end
