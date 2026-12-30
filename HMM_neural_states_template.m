% HMM_neural_states_template.m
%
% Reads a fitted hidden Markov model of population spiking and shows what the
% fit found:
%
%   fit (E, A, posterior)  -> admissible state sequence (confident and held)
%                          -> states named by which behavior each tracks
%                          -> population raster with the states behind it,
%                             the behavior track beneath it, and the
%                             emission matrix beside it
%
% The fit itself is NOT done here. It is done by fit_hmm.py, which writes the
% .h5 this script reads.
%
% WHAT THE MODEL IS. Time is cut into 10 ms bins, and each bin is summarized
% by which units fired in it: if m units spiked in a bin, each of them is 
% given a weight of 1/m in that bin, and a bin with no spikes at all 
% goes entirely to a separate "no spike" symbol. So each bin is described
% by N + 1 weights: one for every unit, plus one for "no spike". Within
% a bin, those N + 1 weights add up to 1.
%
% A state is a characteristic pattern across units. E is K x (N + 1): one row per state, one column per symbol --
% the N units, then "no spike". E(k,s) is the fraction of the population's
% spiking that unit s accounts for while the network is in state k, so each
% row of E adds up to 1 across its N + 1 columns.So E is a relative quantity, 
% not a firing rate. What separates states is which units dominate. 
%
% ----------------------------------------------------------------------------
% INPUTS
% ----------------------------------------------------------------------------
% spike_file   an .h5 in the format fit_hmm.py reads and this script re-reads
%              to draw the raster:
%                /spikes/times   float64, seconds from the start of the
%                                analysis window, every unit's spikes end to
%                                end in unit order
%                /spikes/index   int64, length N+1; unit i owns
%                                times(index(i)+1 : index(i+1))
%                                (0-based offsets, hence the +1)
%                duration_s      root attribute, length of the window in s
%
% fit_file     the .h5 fit_hmm.py writes with --out:
%                E          (K x N+1)  emission, rows sum to 1, last column is
%                                      the "no spike" symbol
%                A          (K x K)    transition, rows sum to 1
%                posterior  (T x K)    P(state k | the whole session) per bin
%                state      (T x 1)    argmax of the posterior, 0-based
%                rates      (K x N)    mean firing rate per unit per state, Hz
%                bin_s, seed, loglik, n_iter, converged  as attributes
%              NOTE MATLAB's h5read returns every dataset TRANSPOSED relative
%              to the shapes above, because HDF5 stores rows first and MATLAB
%              reads columns first. Section 1 transposes them back, which is
%              why the shapes in the code look reversed against this list.
%
% companion_file   a .mat holding what the fit cannot know, because fit_hmm.py
%              is told only about spikes:
%                behav_labels_bins  int8, one per bin, 0 none / 1 / 2 / 3
%                                   indexing state_labels
%                unit_tuning        int8, one per unit, same coding; which
%                                   behavior the unit responds to, measured
%                                   independently of the model. Used only to
%                                   sort the raster into blocks.
%                unit_response_z    double, one per unit; response strength,
%                                   used to sort within each block
%                state_labels       1 x K cell of char, the names to try to
%                                   attach to states (see Section 3)
%                bin_s, n_bins      the grid the fit was run on
%                unit_ids_sess, session_labels, hormone_state   annotation
%
% ANY of these can be replaced by your own data. The only hard requirements
% are that bin_s and n_bins agree between the fit and the companion, and that
% the unit order in the spike file is the unit order in E.
%
% ----------------------------------------------------------------------------
% OUTPUTS
% ----------------------------------------------------------------------------
% state_names        1 x K cell of char, the name attached to each state in
%                    the ORIGINAL fit order
% state_order         1 x K, permutation putting the states in the order the
%                    figure draws them (named states first, in state_labels
%                    order, then any unnamed state)
% admissible_state   n_bins x 1 int8, the state in each bin where the
%                    posterior is confident and sustained, else 0. In the
%                    fit's original state order.
% admissible_share   scalar, fraction of bins that are not 0
% state_occupancy    K x 3, mean posterior for state k during behavior b. This
%                    is the table Section 3 names the states from.
% dwell_self_tx      1 x K, mean dwell time in seconds implied by the diagonal
%                    of A, i.e. bin_s / (1 - A(k,k)). A geometric expectation
%                    from the transition matrix, NOT measured from the state
%                    sequence; the two differ wherever the posterior is
%                    uncertain, and any dwell-time analysis should measure the
%                    sequence rather than read A.
%
% ----------------------------------------------------------------------------
% DEPENDENCIES
% ----------------------------------------------------------------------------
%   MATLAB Statistics and Machine Learning Toolbox (zscore). Everything
%                               else is base MATLAB (h5read, histcounts,
%                               perms).
%   utils/cbrewer and utils/magma, bundled in this folder and added to the
%   path by Section 0.
%
%   The fit comes from fit_hmm.py, which needs Python and the `ssm` package.
%   The demo ships the fit already computed, so this script runs with no
%   Python installed; the README gives the four commands that reproduce it.
%
% MMA, Falkner Lab
% ----------------------------------------------------------------------------

close all
clearvars

%% 0. Configuration

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir) == 1
    script_dir = pwd;   % running section-by-section from the editor
end
addpath(fullfile(script_dir,'utils','cbrewer'));
addpath(fullfile(script_dir,'utils','magma'));
save_dir = fullfile(script_dir,'demo_output');
% save_dir = '<path to output folder>';

% --- admissibility ---
% A state assignment is used only where the model is actually committed to it.
% Two conditions, and both matter for different reasons:
p_admissible   = 0.8;   % the posterior for the winning state must exceed this.
                        % argmax alone would assign a state in every bin,
                        % including bins where the top two states are at 0.34
                        % and 0.33.
min_admissible = 0.1;   % s; and it must hold for at least this long. Without
                        % it the sequence flickers between states for a few
                        % bins at a time around transitions, which is not a
                        % change of population state -- nothing in the data
                        % changes on that timescale -- and which would be
                        % counted as hundreds of extra state visits by any
                        % dwell-time or transition-count analysis downstream.
                        % 100 ms = 10 bins here.

% --- display window ---
% The raster is drawn for a slice, not the whole session: at 10 ms resolution
% a 20 min session is 120,000 columns and nothing is legible. Change these two
% freely -- nothing else in the script depends on them.
win_start_min = 13.75;  % min from the start of the analysis window
win_len_min   = 2;      % min

% --- emission panel ---
% Units are sorted into blocks by which behavior they respond to, and within
% each block by response strength, so that any block structure in the emission
% matrix is visible. The sort is from unit_tuning / unit_response_z, measured
% OUTSIDE the model: the point of the panel is to ask whether states the model
% found with no access to behavior line up with tuning measured separately.
% Set this to 0 to sort by emission z instead, which makes the panel look
% cleaner and tells you nothing, because it sorts the panel by the panel.
if_sort_by_tuning = 1;

%% 1. Load

% --- DEMO DATA -------------------------------------------------------------
% One session packaged with this folder: 285 units over a 1200 s window,
% K = 4 states. Delete this block and uncomment the one below to run on your
% own data.
demo_dir       = fullfile(script_dir,'demo_data');
spike_file     = fullfile(demo_dir,'demo_hmm_spikes.h5');
fit_file       = fullfile(demo_dir,'demo_hmm_fit.h5');
companion_file = fullfile(demo_dir,'demo_hmm_companion.mat');
% ---------------------------------------------------------------------------
% spike_file     = '<path to spikes .h5>';
% fit_file       = '<path to fit .h5>';
% companion_file = '<path to companion .mat>';

C = load(companion_file);
bin_s  = C.bin_s;
n_bins = double(C.n_bins);

spike_times = h5read(spike_file,'/spikes/times');
spike_index = double(h5read(spike_file,'/spikes/index'));
duration_s  = h5readatt(spike_file,'/','duration_s');
n_units     = numel(spike_index) - 1;

% h5read transposes: see the note in INPUTS.
E         = h5read(fit_file,'/E')';                     % K x (N+1)
A         = h5read(fit_file,'/A')';                     % K x K
posterior = double(h5read(fit_file,'/posterior'))';     % T x K
K         = size(posterior,2);

if abs(h5readatt(fit_file,'/','bin_s') - bin_s) > 1e-12
    error('fit was run at bin_s = %g, companion says %g', ...
          h5readatt(fit_file,'/','bin_s'), bin_s);
end
if size(posterior,1) ~= n_bins || numel(C.behav_labels_bins) ~= n_bins
    error('bin counts disagree: posterior %d, behavior %d, companion n_bins %d', ...
          size(posterior,1), numel(C.behav_labels_bins), n_bins);
end
if size(E,2) ~= n_units + 1
    error('E has %d symbols, expected %d units + 1 no-spike symbol', ...
          size(E,2), n_units);
end

fprintf('%s | %s | %d units, %.1f s, %d bins, K = %d\n', ...
        C.session_labels{1}, C.hormone_state, n_units, duration_s, n_bins, K);
% Python writes `converged` as a boolean, which HDF5 stores as a two-valued
% enum; MATLAB reads an enum back as text rather than as a logical, so it
% arrives as the cell {'TRUE'}. Unwrapped rather than worked around, because
% the file is the one fit_hmm.py actually writes.
converged = h5readatt(fit_file,'/','converged');
if iscell(converged) == 1
    converged = converged{1};
else
    converged = char(string(logical(converged)));
end
fprintf('fit: seed %d, %d EM iterations, converged %s, log L %.1f\n', ...
        h5readatt(fit_file,'/','seed'), h5readatt(fit_file,'/','n_iter'), ...
        converged, h5readatt(fit_file,'/','loglik'));

%% 2. Admissible state sequence

[p_max, arg_max] = max(posterior,[],2);

admissible_state = arg_max;
admissible_state(p_max <= p_admissible) = 0;

% Collapse to runs of a constant value, then blank the runs that are too
% short. Walking the runs rather than the bins keeps this O(n_runs).
run_start = [find([true; diff(admissible_state) ~= 0]); numel(admissible_state)+1];
min_bins  = round(min_admissible/bin_s);
for r = 1:numel(run_start)-1
    if run_start(r+1) - run_start(r) < min_bins
        admissible_state(run_start(r):run_start(r+1)-1) = 0;
    end
end
admissible_state = int8(admissible_state);
admissible_share = mean(admissible_state > 0);

fprintf('admissible in %.1f%% of bins (p > %.2f held for >= %g s)\n', ...
        100*admissible_share, p_admissible, min_admissible);

%% 3. Name the states

% fit_hmm.py is given spike times and nothing else, so the states come back in
% whatever order EM happened to find them, with no names: state 2 of one seed
% is not state 2 of the next. Naming them is a separate step, done here, and it
% is the only place behavior enters the analysis of the fit.
%
% Build a K x nBehaviors table of the mean posterior for each state
% during each behavior, then choose the one-to-one assignment of states to
% behaviors that maximizes the total. 
%
behav = double(C.behav_labels_bins(:));
n_behav = max(behav);
behav_names = C.state_labels(1:n_behav);

state_occupancy = zeros(K, n_behav);
for k = 1:K
    for b = 1:n_behav
        state_occupancy(k,b) = mean(posterior(behav == b, k));
    end
end

% K is small (3 or 4), so every permutation can simply be scored.
perm_all  = perms(1:K);
best_total = -Inf;
for p = 1:size(perm_all,1)
    total = sum(state_occupancy(sub2ind(size(state_occupancy), ...
                                        perm_all(p,1:n_behav), 1:n_behav)));
    if total > best_total
        best_total = total;
        pick = perm_all(p,:);       % pick(b) = state assigned to behavior b
    end
end

state_names = cell(1,K);
for b = 1:n_behav
    state_names{pick(b)} = behav_names{b};
end
for k = 1:K
    if isempty(state_names{k}) == 1
        state_names{k} = C.state_labels{K};   % the leftover label
    end
end

% Draw order: named states first in state_labels order, then the rest.
state_order = [pick(1:n_behav) setdiff(1:K, pick(1:n_behav))];
order_inv = zeros(1,K);
order_inv(state_order) = 1:K;        % original state -> position in the figure

% Short forms for the emission panel's tick labels only: they sit in a few
% tens of pixels, and a name as long as 'Unassigned' spills across the
% neighbouring axes. The full names are what the legend and the outputs carry.
state_short = state_names;
for k = 1:K
    if numel(state_short{k}) > 2
        state_short{k} = state_short{k}(1);
    end
end

dwell_self_tx = bin_s ./ (1 - diag(A)');

fprintf('states named %s\n', strjoin(state_names(state_order), ', '));
for b = 1:n_behav
    fprintf('  %-4s mean posterior %.3f during behavior %s, dwell from A %.1f s\n', ...
        state_names{pick(b)}, state_occupancy(pick(b),b), behav_names{b}, ...
        dwell_self_tx(pick(b)));
end

%% 4. Raster on the model's own bin grid

% The raster is drawn on the SAME 10 ms grid the model was fit on
bin_edges = (0:n_bins)*bin_s;
spike_in_bin = false(n_units, n_bins);
for i = 1:n_units
    unit_times = double(spike_times(spike_index(i)+1 : spike_index(i+1)));
    spike_in_bin(i,:) = histcounts(unit_times, bin_edges) > 0;
end

tuning   = double(C.unit_tuning(:))';
strength = double(C.unit_response_z(:))';
emission_z = zscore(double(E(:,1:n_units)), [], 1)';   % N x K, z across states

unit_order  = [];
group_sizes = zeros(1, n_behav);
for g = [1:n_behav 0]            % tuned groups in label order, untuned last
    in_group = find(tuning == g);
    if if_sort_by_tuning == 1
        [~, within] = sort(strength(in_group),'descend');
    else
        [~, within] = sort(emission_z(in_group, pick(max(g,1))),'descend');
    end
    unit_order = [unit_order in_group(within)];   %#ok<AGROW>
    if g > 0
        group_sizes(g) = numel(in_group);
    end
end
group_edges = cumsum(group_sizes);   % horizontal rules between tuning blocks

win = round(win_start_min*60/bin_s) + (1:round(win_len_min*60/bin_s));
win = win(win >= 1 & win <= n_bins);
n_win = numel(win);
if n_win == 0
    error('display window starts past the end of the session');
end

%% 5. Figure

state_ct1 = cbrewer('qual','Dark2',8);
state_ct2 = cbrewer('qual','Set1',8);
color_of = containers.Map( ...
    {'M','F','NS','Unassigned'}, ...
    {[0.2 0.2 0.7], state_ct2(1,:), state_ct1(1,:), [0.5 0.5 0.5]});
state_colors = cell2mat(cellfun(@(n) color_of(n), state_names(state_order),'uni',0)');

behav_ct = {cbrewer('seq','Blues',10,'pchip'), ...
            cbrewer('seq','RdPu',10,'pchip'), ...
            cbrewer('seq','Greens',10,'pchip')};
behav_colors = cell2mat(cellfun(@(c) c(7,:), behav_ct(1:n_behav),'uni',0)');

fig_px = [1560 780];   % figure size in pixels; also sets the exported page
fig = figure('Color','w','Position',[40 40 fig_px]);

drawnow;
fig.Position = [40 40 fig_px];

% --- raster, with the states shaded behind it ---
ax_raster = axes('Position',[0.075 0.26 0.735 0.68]);
hold(ax_raster,'on');

% One patch per contiguous admissible run. 
adm_win = double(admissible_state(win));
rs = find([true; diff(adm_win) ~= 0]);
re = [rs(2:end)-1; n_win];
for ii = 1:numel(rs)
    st = adm_win(rs(ii));
    if st == 0
        continue        % not confident here: leave the background blank
    end
    patch(ax_raster, [rs(ii)-0.5 rs(ii)-0.5 re(ii)+0.5 re(ii)+0.5], ...
          [0.5 n_units+0.5 n_units+0.5 0.5], state_colors(order_inv(st),:), ...
          'FaceAlpha',0.18,'EdgeAlpha',0);
end

% Every spike as one short vertical segment
[row_i, col_i] = find(spike_in_bin(unit_order, win));
plot(ax_raster, reshape([col_i col_i nan(size(col_i))]',[],1), ...
                reshape([row_i-0.5 row_i+0.5 nan(size(row_i))]',[],1), ...
     '-','Color','k','LineWidth',0.5);
for e = group_edges
    plot(ax_raster,[0.5 n_win+0.5],(e+0.5)*[1 1], ...
         '-','Color',[0.6 0.6 0.6],'LineWidth',0.75);
end
set(ax_raster,'YDir','reverse','XTick',[],'Box','off','FontSize',12);
ylim(ax_raster,[0.5 n_units+0.5]);
xlim(ax_raster,[0.5 n_win+0.5]);
ylabel(ax_raster, sprintf('Units'));

% Posterior over the raster, on its own right-hand axis. 
yyaxis(ax_raster,'right');
hold(ax_raster,'on');
h_post = gobjects(1,K);
for k = 1:K
    plot(ax_raster, posterior(win,state_order(k)), ...
         '-','Color','w','LineWidth',2.5);
    h_post(k) = plot(ax_raster, posterior(win,state_order(k)), ...
                     '-','Color',state_colors(k,:),'LineWidth',1.25);
end
ylim(ax_raster,[0 1]);
ylabel(ax_raster,'P(neural state)');
ax_raster.YAxis(1).Color = 'k';
ax_raster.YAxis(2).Color = 'k';
title(ax_raster, sprintf('K = %d states', K),'Interpreter','none');

% --- the two tracks: what the model says, and what the animal did ---
% Deliberately stacked and the same width as the raster, so that the question
% the figure exists to answer -- do they line up -- is answered by looking
% down a column.
ax_neural = axes('Position',[0.075 0.205 0.735 0.045]);
neural_row = zeros(1,n_win);
is_adm = adm_win(:)' > 0;
neural_row(is_adm) = order_inv(adm_win(is_adm));
imagesc(ax_neural, 1:n_win, 1, neural_row);
colormap(ax_neural, [1 1 1; state_colors]);   % 0 -> white
clim(ax_neural, [-0.5 K+0.5]);
set(ax_neural,'YTick',[],'XTick',[],'Box','off');
xlim(ax_neural,[0.5 n_win+0.5]);
ylabel(ax_neural,'Neural ','Rotation',0, ...
       'HorizontalAlignment','right','VerticalAlignment','middle');

ax_behav = axes('Position',[0.075 0.150 0.735 0.045]);
imagesc(ax_behav, 1:n_win, 1, behav(win)');
colormap(ax_behav, [1 1 1; behav_colors]);
clim(ax_behav, [-0.5 n_behav+0.5]);
set(ax_behav,'YTick',[],'Box','off');
xlim(ax_behav,[0.5 n_win+0.5]);
x_ticks = 0:(30/bin_s):n_win;
set(ax_behav,'XTick',x_ticks,'XTickLabel',round(x_ticks*bin_s));
xlabel(ax_behav,'Time in window (s)');
ylabel(ax_behav,'Behavior ','Rotation',0, ...
       'HorizontalAlignment','right','VerticalAlignment','middle');

leg = legend(ax_raster, h_post, state_names(state_order), ...
             'Orientation','horizontal','Box','off');
leg.FontSize = 11;
leg.Title.String = 'Neural state';
leg.Title.FontWeight = 'normal';
leg.Title.FontSize = 11;

hold(ax_behav,'on');
h_behav = gobjects(1,n_behav);
for b = 1:n_behav
    h_behav(b) = patch(ax_behav,'XData',nan(1,4),'YData',nan(1,4), ...
                       'FaceColor',behav_colors(b,:),'EdgeColor','none');
end
leg_behav = legend(ax_behav, h_behav, behav_names, ...
                   'Orientation','horizontal','Box','off');
leg_behav.FontSize = 11;
leg_behav.Title.String = 'Behavior';
leg_behav.Title.FontWeight = 'normal';
leg_behav.Title.FontSize = 11;

drawnow;
leg.Position(1:2)       = [0.47 - leg.Position(3), 0.035];
leg_behav.Position(1:2) = [0.51, 0.035];

% --- emission matrix ---
% z-scored across states, per unit. Unit order and the block rules are the same 
% as the raster, so a row here is the row at the same height there.
ax_emis = axes('Position',[0.855 0.26 0.075 0.68]);
imagesc(ax_emis, 1:K, 1:n_units, emission_z(unit_order, state_order));
colormap(ax_emis, magma(256));
set(ax_emis,'YTick',[],'XTick',1:K,'XTickLabel',state_short(state_order), ...
    'XTickLabelRotation',0,'FontSize',11);
xlim(ax_emis,[0.5 K+0.5]);
ylim(ax_emis,[0.5 n_units+0.5]);
hold(ax_emis,'on');
for e = group_edges
    plot(ax_emis,[0.5 K+0.5],(e+0.5)*[1 1], ...
         '-','Color',[0.6 0.6 0.6],'LineWidth',0.75);
end
title(ax_emis,{'Emissions','(z across states)'},'FontWeight','normal','FontSize',11);
cb = colorbar(ax_emis,'Location','southoutside');
cb.Position = [0.855 0.175 0.075 0.016];

%% 6. Save

if exist(save_dir,'dir') == 0
    mkdir(save_dir);
end
set(fig,'PaperUnits','inches','PaperPosition',[0 0 fig_px/96], ...
        'PaperSize',fig_px/96);
print(fig, fullfile(save_dir,'hmm_neural_states.png'),'-dpng','-r200');
save(fullfile(save_dir,'hmm_neural_states.mat'), ...
     'state_names','state_order','admissible_state','admissible_share', ...
     'state_occupancy','dwell_self_tx','bin_s','-v7');
fprintf('saved figure and outputs to %s\n', save_dir);
