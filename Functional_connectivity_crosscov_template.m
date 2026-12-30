% Functional_connectivity_crosscov_template.m
%
% Pairwise functional connectivity from simultaneously recorded spike trains.
%
%   binned spikes -> all-pairs cross-covariance -> 3-sigma significance
%                 -> peak-lag inclusion gate -> adjacency matrix / node degree
%                 -> graph visualization
%                 -> within- vs between-ensemble connectivity as a unit-wise chord plot
%
% Cross-covariance is computed for BOTH signs: pairs whose covariance exceeds
% +3 sigma (co-activation) and pairs that fall below -3 sigma (anti-coactivation)
% are both detected and labelled in Section 4. Everything downstream of
% Section 5 is run here on the positive pairs only. 
% The same sections can be re-run on the negative pairs by
% switching xcov_sign in Section 0 - the code paths are identical, only the
% pair subset changes.
%
% ----------------------------------------------------------------------------
% TWO WAYS TO RUN THIS
% ----------------------------------------------------------------------------
%
%   run_all_pairs = 1   Compute from spike times. Needs spike_times_sess and
%                       analysis_window_sess.
%
%   run_all_pairs = 0   Load finished adjacency matrices instead, via
%                       adjacency_sess. Sections 3-5 are skipped. This is how
%                       the bundled demo runs to illustrate graph and chord
%                       plots
%
% Either way Section 2 computes the cross-covariance of ONE example pair from
% its raw spike times, so the per-pair arithmetic that produces an edge is shown
%
% ----------------------------------------------------------------------------
% INPUTS
% ----------------------------------------------------------------------------
% EXAMPLE PAIR (Section 2; always required)
%
% pair_spikes
%   1 x 2 cell of spike-time vectors in seconds, on the recording clock.
%
% pair_window
%   [t_start t_end] in seconds on the same clock.
%
% pair_unit_ids
%   [1 x 2] cluster IDs. Annotation only.
%
% pair_sess_label
%   char. Annotation only.
%
% POPULATION, when run_all_pairs = 0
%
% adjacency_sess
%   1 x nSessions cell, each [nUnits x nUnits] symmetric and weighted by the
%   peak covariance, zero where a pair is not connected. Must already have
%   whatever lag and significance gates you intend - this script applies none
%   of them to a matrix it did not build.
%
% POPULATION, when run_all_pairs = 1
%
% spike_times_sess
%   1 x nSessions cell. Each cell is a 1 x nUnits cell of spike-time vectors
%   in seconds on the recording clock (not aligned, not binned).
%
% analysis_window_sess
%   1 x nSessions cell. Each cell is [t_start t_end] in seconds on the same
%   clock, delimiting the epoch connectivity is computed over.
%     - here: habituation, animal alone in the arena, no stimulus
%     - same duration in every session being compared. The significance
%       threshold in Section 4 shrinks as 1/sqrt(nBins), so a longer session is
%       a more sensitive session. Section 3 enforces this by truncating
%       every window to analysis_dur.
%
% POPULATION, either way
%
% ensemble_id_sess
%   1 x nSessions cell of [nUnits x 1] numeric ensemble assignment per unit.
%   0 = unassigned/untuned and is excluded from the within-vs-between and chord
%   analyses; 1..nEnsembles index into ensemble_labels.
%     - here: the preferred-state label from the lifetime-sparseness template
%
% unit_ids_sess
%   1 x nSessions cell of [1 x nUnits] numeric cluster IDs. Annotation only.
%
% session_labels
%   1 x nSessions cell of char. Annotation only.
%
% ensemble_labels
%   1 x nEnsembles cell of char.
%
% ----------------------------------------------------------------------------
% OUTPUTS
% ----------------------------------------------------------------------------
% pair_clu1/pair_clu2   1 x nSessions cell, [nPairs x 1] unit indices per pair
% pair_xcov             1 x nSessions cell, [nPairs x nLags] cross-covariance
% pair_sig              1 x nSessions cell, [nPairs x 1] +1 / -1 / 0
% pair_strength         1 x nSessions cell, [nPairs x 1] signed peak covariance
% pair_lag              1 x nSessions cell, [nPairs x 1] peak lag, ms
% pair_included         1 x nSessions cell, [nPairs x 1] logical, passes Sec. 4
% adjacency_sess        1 x nSessions cell, [nUnits x nUnits] weighted, symmetric
% degree_norm_sess      1 x nSessions cell, [nUnits x 1] degree / (nUnits-1)
% within_conn_prob      [nSessions x nEnsembles]
% between_conn_prob     [nSessions x nEnsembles x nEnsembles]
%
% ----------------------------------------------------------------------------
% DEPENDENCIES
% ----------------------------------------------------------------------------
%   Base MATLAB only (graph, degree, histcounts, smoothdata). No toolbox.
%
% MMA, Falkner Lab
% ----------------------------------------------------------------------------

close all
clearvars

%% 0. Configuration
% Random-number seed. The only random draw is the horizontal jitter used
% to spread points in the swarm plot of Section 6, so the seed affects where
% those points sit and nothing else. It is set here only so that repeated runs
% produce an identical figure.
rng(0,'twister');

% Outputs are written to a demo_output/ folder beside this script, so repeated
% runs do not scatter .mat files into whatever folder MATLAB happens to be in
% (run() changes the working directory to the script's folder, pwd does not).
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir) == 1
    script_dir = pwd;   % running section-by-section from the editor
end
save_dir = fullfile(script_dir,'demo_output');
% save_dir = '<path to output folder>';

% --- where the population connectivity comes from ---
% 0 = load finished adjacency matrices; 1 = compute them from spike times.
% See "TWO WAYS TO RUN THIS" in the header.
run_all_pairs = 0;

% --- binning and lag range ---
bin_size    = 0.001;   % s; 1 ms bins, so a bin holds 0 or 1 spike for most units
max_lag_ms  = 25;      % cross-covariance computed over -max_lag_ms..+max_lag_ms
analysis_dur = 600;    % s; every session truncated to this, see INPUTS

% --- significance ---
smooth_bins = 4;       % gaussian smoothing of the covariance before peak picking
n_sigma     = 3;       % threshold in SD of the rate-matched independent null

% --- peak-lag inclusion gate (Section 5) ---
lag_window_ms    = 5;  % |peak lag| must be <= this
exclude_zero_lag = 1;  % and must not be exactly 0

% --- which sign to carry downstream of Section 5 ---
xcov_sign = 1;         % +1 = co-activated pairs; -1 = anti-coactivated pairs
if xcov_sign > 0
    xcov_label = '+ xcov';
else
    xcov_label = '- xcov';
end


% --- figures ---
example_sess = 1;
n_example_pairs = 8;
col_pos = [0.8500 0.3250 0.0980];
col_neg = [0.0000 0.4470 0.7410];

% --- example pair (Section 2) ---
% Number of shuffles used to draw the null band. These are for display only:
% the significance test is the analytic confidence limit, not the shuffles.
% Shuffling destroys spike timing while keeping each train's spike count, so
% the band shows what this pair's covariance looks like with the timing
% relationship removed and nothing else changed.
n_pair_shuffles = 50;

%% 1. Load inputs
% Replace with however your sorted spikes and tuning assignments are stored.
% The only requirement is that this section populates the variables documented
% above.

% root          = '<path to data>';
% subject_dir   = fullfile(root,'<subject folder>');
% temp          = load(fullfile(subject_dir,'sessionwise_spikes_and_tuning.mat'));
% spike_times_sess      = temp.spike_times_sess;       % run_all_pairs = 1 only
% analysis_window_sess  = temp.analysis_window_sess;   % run_all_pairs = 1 only
% adjacency_sess        = temp.adjacency_sess;         % run_all_pairs = 0 only
% pair_spikes           = temp.pair_spikes;
% pair_window           = temp.pair_window;
% pair_unit_ids         = temp.pair_unit_ids;
% pair_sess_label       = temp.pair_sess_label;
% ensemble_id_sess      = temp.ensemble_id_sess;
% unit_ids_sess         = temp.unit_ids_sess;
% session_labels        = temp.session_labels;
% ensemble_labels       = {'M-tuned','F-tuned','A-tuned'};

% --- bundled demo ---
% One example pair as raw spike times, and two sessions as finished adjacency
% matrices. The file stores the positive and negative matrices separately so
% that xcov_sign can be switched without rebuilding anything; load(...) then
% disp(demo_source) for what was packaged and how.
temp = load(fullfile(script_dir,'demo_data','demo_connectivity.mat'));
pair_spikes      = temp.pair_spikes;
pair_window      = temp.pair_window;
pair_unit_ids    = temp.pair_unit_ids;
pair_sess_label  = temp.pair_sess_label;
ensemble_id_sess = temp.ensemble_id_sess;
unit_ids_sess    = temp.unit_ids_sess;
session_labels   = temp.session_labels;
ensemble_labels  = temp.ensemble_labels;
if xcov_sign > 0
    adjacency_sess = temp.adjacency_pos_sess;
else
    adjacency_sess = temp.adjacency_neg_sess;
end
clear temp

if exist('pair_spikes','var') == 0
    error('Supply the inputs listed in the header in Section 1.');
end
if run_all_pairs == 1 && exist('spike_times_sess','var') == 0
    error('run_all_pairs = 1 needs spike_times_sess; supply it or set the flag to 0.');
end
if run_all_pairs == 0 && exist('adjacency_sess','var') == 0
    error('run_all_pairs = 0 needs adjacency_sess; supply it or set the flag to 1.');
end

if run_all_pairs == 1
    n_sessions = numel(spike_times_sess);
else
    n_sessions = numel(adjacency_sess);
end
n_ensembles  = numel(ensemble_labels);
max_lag_bins = round((max_lag_ms/1000)/bin_size);
lag_axis_ms  = (-max_lag_bins:max_lag_bins)*bin_size*1000;
n_lags       = numel(lag_axis_ms);

pair_clu1     = cell(1,n_sessions);
pair_clu2     = cell(1,n_sessions);
pair_xcov     = cell(1,n_sessions);
pair_sig      = cell(1,n_sessions);
pair_strength = cell(1,n_sessions);
pair_lag      = cell(1,n_sessions);
pair_confid   = cell(1,n_sessions);
n_units_sess  = zeros(1,n_sessions);

%% 2. One example pair, start to finish
% The whole detection method on two units. Everything in Section 4 is 
% this arithmetic applied to every pair at once

a = histcounts(pair_spikes{1}, pair_window(1):bin_size:pair_window(2))';
b = histcounts(pair_spikes{2}, pair_window(1):bin_size:pair_window(2))';
D = numel(a);

% xcorr returns C(k) = sum_n a(n+k)*b(n) for k = -max_lag_bins..+max_lag_bins.
C_pair   = xcorr(a, b, max_lag_bins);
Pa_pair  = sum(a)/D;
Pb_pair  = sum(b)/D;
Q_pair   = C_pair/D - Pa_pair*Pb_pair;       % the cross-covariance
Q_pair_sm = smoothdata(Q_pair,'gaussian',smooth_bins);
CL_pair  = n_sigma * sqrt((Pa_pair*Pb_pair)/D);

[pk_pair, pk_col]   = max(Q_pair_sm);
[tr_pair, tr_col]   = min(Q_pair_sm);
pk_lag_pair = lag_axis_ms(pk_col);
tr_lag_pair = lag_axis_ms(tr_col);

% Shuffled null, for display. Permuting the bins of each train keeps its spike
% count, and so keeps Pa, Pb and therefore the confidence limit, while
% destroying when the spikes happened relative to each other.
Q_shuf = zeros(n_pair_shuffles, n_lags);
for sh = 1:n_pair_shuffles
    as = a(randperm(D));
    bs = b(randperm(D));
    Q_shuf(sh,:) = smoothdata(xcorr(as,bs,max_lag_bins)/D - Pa_pair*Pb_pair, ...
        'gaussian', smooth_bins);
end

% a window of the two spike trains where the coupling is visible for illustration
spk_a = find(a > 0);
spk_b = find(b > 0);

% Positive peak lag means b leads and a follows (see the convention note in
% Section 4), so pair each spike of the leader against the follower.
if pk_lag_pair >= 0
    lead_spk = spk_b;  foll_spk = spk_a;
else
    lead_spk = spk_a;  foll_spk = spk_b;
end
off_lo = abs(pk_lag_pair) - 1;
off_hi = abs(pk_lag_pair) + 1;

is_paired = false(size(lead_spk));
for k = 1:numel(lead_spk)
    is_paired(k) = any(foll_spk >= lead_spk(k)+off_lo & ...
                       foll_spk <= lead_spk(k)+off_hi);
end
paired_spk = lead_spk(is_paired);

show_ms   = 300;                       % width of the window to draw
step_ms   = 50;                        % how finely to slide it
best_score = -Inf;
win_start  = 1;
for s0 = 1:step_ms:(D - show_ms)
    n_paired = nnz(paired_spk >= s0 & paired_spk < s0 + show_ms);
    n_all    = nnz(spk_a >= s0 & spk_a < s0 + show_ms) + ...
               nnz(spk_b >= s0 & spk_b < s0 + show_ms);
    score = 10*n_paired - n_all;
    if score > best_score
        best_score = score;
        win_start  = s0;
    end
end

win_idx = win_start:(win_start + show_ms - 1);
t_a = spk_a(spk_a >= win_idx(1) & spk_a <= win_idx(end)) - win_idx(1);
t_b = spk_b(spk_b >= win_idx(1) & spk_b <= win_idx(end)) - win_idx(1);

figure('Color','w','Position',[100 100 1250 430]);

subplot(1,2,1);
hold on
for x = t_a(:)'
    plot([x x], [ 0.15  1.0], '-', 'Color', col_pos, 'LineWidth', 1.4);
end
for x = t_b(:)'
    plot([x x], [-1.0 -0.15], '-', 'Color', col_neg, 'LineWidth', 1.4);
end
ylim([-1.35 1.25]); xlim([0 show_ms]);
yticks([-0.6 0.6]);
yticklabels({sprintf('unit %d',pair_unit_ids(2)), sprintf('unit %d',pair_unit_ids(1))});
xlabel('Time (ms)');
title('Example window of spike trains');
box off

subplot(1,2,2);
hold on
h_sh = plot(lag_axis_ms, Q_shuf, '-', 'Color',[0.75 0.75 0.75]);
h_q  = plot(lag_axis_ms, Q_pair_sm, '-', 'Color',col_pos, 'LineWidth',1.5);
h_cl = plot(lag_axis_ms([1 end]),  CL_pair*[1 1], '--','Color',[0.2 0.2 0.2]);
plot(lag_axis_ms([1 end]), -CL_pair*[1 1], '--','Color',[0.2 0.2 0.2]);
xline(0,'r-');
xlabel('Lag (ms)'); ylabel('Cross-covariance');
legend([h_q h_cl h_sh(1)], ...
    {'Cross-covariance',sprintf('%d sigma limit',n_sigma),'Shuffled'}, ...
    'Box','off','Location','northwest');
xlim(lag_axis_ms([1 end]));
title(sprintf('Peak %.2g at %+d ms', pk_pair, pk_lag_pair));
box off

sgtitle('Example pair');

% What the two gates make of this pair: significant by the covariance test, and
% then whether its peak lag is short enough and not exactly zero.
if pk_pair > CL_pair
    pair_verdict = sprintf('co-activated (+%d sigma)', n_sigma);
    pair_gate_lag = pk_lag_pair;
elseif tr_pair < -CL_pair
    pair_verdict = sprintf('anti-coactivated (-%d sigma)', n_sigma);
    pair_gate_lag = tr_lag_pair;
else
    pair_verdict  = 'not significant';
    pair_gate_lag = NaN;
end
if isnan(pair_gate_lag) == 0
    if abs(pair_gate_lag) <= lag_window_ms && ...
            (exclude_zero_lag == 0 || pair_gate_lag ~= 0)
        pair_verdict = sprintf('%s, passes the lag gate', pair_verdict);
    else
        pair_verdict = sprintf('%s, REMOVED by the lag gate', pair_verdict);
    end
end

fprintf(['example pair (units %d, %d, %s): %d and %d spikes over %.0f s\n' ...
         '  peak %+.3g at %+d ms, trough %+.3g at %+d ms, %d-sigma limit %.3g\n' ...
         '  -> %s\n'], ...
    pair_unit_ids(1), pair_unit_ids(2), pair_sess_label, sum(a), sum(b), ...
    pair_window(2)-pair_window(1), pk_pair, pk_lag_pair, tr_pair, tr_lag_pair, ...
    n_sigma, CL_pair, pair_verdict);

if run_all_pairs == 1

for s = 1:n_sessions

%% 3. Bin spikes over a duration-matched window

spikes = spike_times_sess{s};
win    = analysis_window_sess{s};

n_units = numel(spikes);
n_units_sess(s) = n_units;

% Truncate rather than use the whole window, so every session contributes the
% same number of bins and the Section 4 threshold is identically sensitive.
t_start = win(1);
t_end   = min(win(2), win(1) + analysis_dur);
if (t_end - t_start) < analysis_dur
    warning('%s: window is %.1f s, shorter than analysis_dur = %.1f s.', ...
        session_labels{s}, t_end - t_start, analysis_dur);
end

edges = t_start:bin_size:t_end;

S = zeros(n_units, numel(edges)-1, 'single');
for clu = 1:n_units
    S(clu,:) = histcounts(spikes{clu}, edges);
end

N = size(S,2);   % number of bins

%% 4. All-pairs cross-covariance and 3-sigma significance
% For a pair (a,b) of binned trains, with D = N bins:
%
%   C(k)  = sum_n a(n+k)*b(n)        raw coincidence count at lag k
%   Pab   = C(k)/N                   joint spike probability per bin
%   Pa    = sum(a)/N,  Pb = sum(b)/N marginal spike probability per bin
%   Qab   = Pab - Pa*Pb              <-- the cross-COVARIANCE
%
% Subtracting Pa*Pb is the whole point. It removes the coincidences that two
% independent trains with these same firing rates would produce by chance, so a
% pair of high-rate units does not look connected merely by being high-rate.
% Qab is what is thresholded, never the raw correlogram.
%
%   CL = n_sigma * sqrt(Pa*Pb/N)
%
% is the SD of Qab under a rate-matched independent-Poisson null, so the
% threshold is per-pair: it scales with both units' rates and with 1/sqrt(N).
% The test asks whether ANY of the n_lags lags crosses CL, so it is not a
% single comparison. 
% Computed by matrix product rather than pair-by-pair xcorr. For each lag k,
%   S(:,1+k:N) * S(:,1:N-k)'
% is sum_n s_i(n+k)*s_j(n) for every (i,j) at once, i.e. exactly C(k) for all
% pairs. 

rate_per_bin = double(sum(S,2))/N;               % [nUnits x 1] = Pa
PaPb         = rate_per_bin * rate_per_bin';     % [nUnits x nUnits]

% Assemble the full -max_lag..+max_lag covariance for the upper-triangle pairs.
% Each lag's product is read out and discarded rather than stacked into an
% [nUnits x nUnits x nLags] array, which would be the largest object here.
[i_idx, j_idx] = find(triu(true(n_units), 1));
n_pairs = numel(i_idx);

lin_pos = sub2ind([n_units n_units], i_idx, j_idx);   % (i,j) -> lags >= 0
lin_neg = sub2ind([n_units n_units], j_idx, i_idx);   % (j,i) -> lags <= 0

xcov_mat = zeros(n_pairs, n_lags);
for k = 0:max_lag_bins
    slice = double(S(:, 1+k:N) * S(:, 1:N-k)');
    xcov_mat(:, max_lag_bins+1+k) = slice(lin_pos);
    xcov_mat(:, max_lag_bins+1-k) = slice(lin_neg);
end

xcov_mat = xcov_mat/N - PaPb(lin_pos);           % C/N - Pa*Pb = Qab
confid   = n_sigma * sqrt(PaPb(lin_pos)/N);      % [nPairs x 1]

xcov_sm = smoothdata(xcov_mat, 2, 'gaussian', smooth_bins);

[peak_val,   peak_col]   = max(xcov_sm, [], 2);
[trough_val, trough_col] = min(xcov_sm, [], 2);

% A correlogram can cross BOTH limits: a peak above +n_sigma somewhere and a
% trough below -n_sigma somewhere else. A peak followed by a trough is
% the ordinary signature of an excitatory interaction: once the follower has
% been driven to spike it is refractory and then hyperpolarized, so it fires
% below its own baseline for some milliseconds afterwards, and any disynaptic
% feedback inhibition lands in the same place. Excitation that leaves a trough
% behind it is expected.
% The converse is not a common motif. If one unit mainly
% suppresses the other, there is no reason for the suppressed unit to then
% drive the first one above baseline.

crosses_pos = peak_val   >  confid;
crosses_neg = trough_val < -confid;

is_pos = crosses_pos;                        % both crossed -> co-activated
is_neg = crosses_neg & crosses_pos == 0;     % only an unopposed trough

sig_s      = zeros(n_pairs,1);
strength_s = zeros(n_pairs,1);
lag_s      = nan(n_pairs,1);

sig_s(is_neg)      = -1;
strength_s(is_neg) = trough_val(is_neg);
lag_s(is_neg)      = lag_axis_ms(trough_col(is_neg));

sig_s(is_pos)      = 1;
strength_s(is_pos) = peak_val(is_pos);
lag_s(is_pos)      = lag_axis_ms(peak_col(is_pos));

% Lag sign convention. xcorr-style C(k) = sum_n a(n+k)*b(n) is large when a's
% spikes fall k bins AFTER b's, so a positive peak lag means clu2 leads clu1.

pair_clu1{s}     = i_idx;
pair_clu2{s}     = j_idx;
pair_xcov{s}     = xcov_mat;
pair_sig{s}      = sig_s;
pair_strength{s} = strength_s;
pair_lag{s}      = lag_s;
pair_confid{s}   = confid;


end

%% 5. Peak-lag inclusion gate
% Two separate criteria, for two separate reasons.
%
% exclude_zero_lag: a peak at exactly 0 ms is the signature of shared input,
% not of a transmission delay between the pair. It is also where every artifact
% that hits both units simultaneously lands - movement, electrical noise, and
% spike-sorting crosstalk. Dropping lag 0 also removes real shared-input pairs;
%
% lag_window_ms: short-latency interactions appear within a few ms.

pair_included = cell(1,n_sessions);
for s = 1:n_sessions
    lag_ok = abs(pair_lag{s}) <= lag_window_ms;
    if exclude_zero_lag == 1
        lag_ok = lag_ok & pair_lag{s} ~= 0;
    end
    pair_included{s} = pair_sig{s} == xcov_sign & lag_ok;

    n_sign = nnz(pair_sig{s} == xcov_sign);
    fprintf('%s: %d of %d sign-matched pairs survive the lag gate (%.1f%%)\n', ...
        session_labels{s}, nnz(pair_included{s}), n_sign, ...
        100*nnz(pair_included{s})/max(n_sign,1));
end

% --- peak-lag distribution, and what the gate removes ---
figure('Color','w','Position',[100 100 1200 400]);

subplot(1,3,1);
lags_pooled = vertcat(pair_lag{:});
sigs_pooled = vertcat(pair_sig{:});
lag_edges   = (lag_axis_ms(1)-0.5):1:(lag_axis_ms(end)+0.5);   % one bin per lag
histogram(lags_pooled(sigs_pooled == 1), lag_edges, ...
    'FaceColor',col_pos,'EdgeColor','none');
hold on
histogram(lags_pooled(sigs_pooled == -1), lag_edges, ...
    'FaceColor',col_neg,'EdgeColor','none');
xline(-lag_window_ms,'k--'); xline(lag_window_ms,'k--'); xline(0,'r-');
xlabel('Peak lag (ms)'); ylabel('Pairs');
legend({'positive','negative'},'Box','off');
title('Peak-lag distribution, all sessions');
box off

% --- example cross-covariance traces with their own confidence limits ---
s  = example_sess;
ex = find(pair_included{s}, n_example_pairs);

subplot(1,3,2);
hold on
for k = 1:numel(ex)
    plot(lag_axis_ms, smoothdata(pair_xcov{s}(ex(k),:),'gaussian',smooth_bins), ...
        '-','Color',col_pos);
    % each pair gets its OWN limit, because CL depends on that pair's rates
    plot(lag_axis_ms([1 end]),  pair_confid{s}(ex(k))*[1 1], ':','Color',[0.5 0.5 0.5]);
    plot(lag_axis_ms([1 end]), -pair_confid{s}(ex(k))*[1 1], ':','Color',[0.5 0.5 0.5]);
end
xline(0,'r-');
xlabel('Lag (ms)'); ylabel('Cross-covariance');
title(sprintf('%s: %d included pairs',session_labels{s},numel(ex)));
box off

subplot(1,3,3);
plot(1:n_sessions, cellfun(@nnz,pair_included), 'o-','Color',col_pos,'LineWidth',1.5);
xticks(1:n_sessions); xticklabels(session_labels);
xlim([0.5 n_sessions+0.5]);
ylabel('Included pairs');
title('Included pairs per session');
box off

end   % run_all_pairs == 1

%% 6. Adjacency matrix, node degree and graph visualization
% The adjacency matrix is symmetric and weighted by the peak covariance. Degree
% is the number of distinct partners; normalized by (nUnits - 1)
%
% With run_all_pairs = 0 the matrix is taken as given and only the degrees are
% derived from it.

degree_sess      = cell(1,n_sessions);
degree_norm_sess = cell(1,n_sessions);

if run_all_pairs == 1
    adjacency_sess = cell(1,n_sessions);
    for s = 1:n_sessions
        n_units = n_units_sess(s);
        A   = zeros(n_units);
        inc = find(pair_included{s});
        for k = 1:numel(inc)
            i1 = pair_clu1{s}(inc(k));
            i2 = pair_clu2{s}(inc(k));
            A(i1,i2) = pair_strength{s}(inc(k));
            A(i2,i1) = pair_strength{s}(inc(k));
        end
        adjacency_sess{s} = A;
    end
else
    pair_included = cell(1,n_sessions);
    for s = 1:n_sessions
        A = adjacency_sess{s};
        if size(A,1) ~= size(A,2)
            error('adjacency_sess{%d} is %dx%d; it must be square.', ...
                s, size(A,1), size(A,2));
        end
        if isequal(A, A') == 0
            error('adjacency_sess{%d} is not symmetric.', s);
        end
        n_units_sess(s) = size(A,1);
        [i_idx, j_idx] = find(triu(A ~= 0, 1));
        pair_clu1{s}     = i_idx;
        pair_clu2{s}     = j_idx;
        pair_strength{s} = A(sub2ind(size(A), i_idx, j_idx));
        pair_included{s} = true(numel(i_idx),1);
    end
end

for s = 1:n_sessions
    if numel(ensemble_id_sess{s}) ~= n_units_sess(s)
        error('session %d: %d ensemble ids for %d units.', ...
            s, numel(ensemble_id_sess{s}), n_units_sess(s));
    end
    G = graph(abs(adjacency_sess{s}),'upper');
    degree_sess{s}      = degree(G);
    degree_norm_sess{s} = degree_sess{s}/(numnodes(G)-1);
end

% Ensemble colours, used by the chord plot in Section 8. 
if n_ensembles <= 3
    ens_colors = [0.258824 0.572549 0.776471      % 1
                  0.866667 0.203922 0.592157      % 2
                  0.254902 0.670588 0.364706];    % 3
    ens_colors = ens_colors(1:n_ensembles,:);
else
    ens_colors = lines(n_ensembles);
end
col_untuned = [0.5 0.5 0.5];

node_face_alpha = 0.8;

% Colour limit for the degree map. Fixed rather than per-panel, for the same
% reason the marker-size reference below is: a node of a given degree has to be
% the same colour in every session
degree_clim = [0 0.15];

% Marker size maps normalized degree onto [4 8], saturating at
% degree_ref_for_size. The reference is a FIXED number rather than each
% panel's own maximum, so a node of a given degree is the same size in every
% session
marker_size_range   = [4 8];
degree_ref_for_size = 0.25;

% --- force-layout graph, nodes coloured and sized by degree ---

figure('Color','w','Position',[100 100 min(1700, 560*n_sessions) 500]);
for s = 1:n_sessions
    ax = subplot(1,n_sessions,s);
    hold(ax,'on');

    A    = abs(adjacency_sess{s});
    deg  = degree_sess{s};
    degn = degree_norm_sess{s};

    G = graph(A,'upper');

    m_lo = marker_size_range(1);
    m_hi = marker_size_range(2);
    marker_size = m_lo + (m_hi-m_lo)*(degn/degree_ref_for_size);
    marker_size = min(max(marker_size, m_lo), m_hi);

    p = plot(G,'Layout','force');
    p.NodeLabel  = {};
    p.NodeColor  = 'none';        % nodes are redrawn as a scatter overlay below
    p.MarkerSize = marker_size;
    p.EdgeColor  = [0.5 0.5 0.5];
    p.EdgeAlpha  = 0.6;
    if numedges(G) > 0
        p.LineWidth = rescale(G.Edges.Weight, 0.5, 3);
    end

    % Isolated units have no edge to be pulled by, so a force layout cannot
    % place them. Scattering them in a ring around the network
    % but the location of the isolated nodes has no significance
    connected = find(deg > 0);
    isolated  = find(deg == 0);
    if isempty(connected) == 1
        warning('%s: no connected units; leaving the layout untouched.', ...
            session_labels{s});
    elseif isempty(isolated) == 0
        x_lim = [min(p.XData(connected)) max(p.XData(connected))];
        y_lim = [min(p.YData(connected)) max(p.YData(connected))];
        rX    = diff(x_lim)*0.6;
        rY    = diff(y_lim)*0.6;
        th_r  = rand(1,numel(isolated))*2*pi;
        r_r   = 1 + rand(1,numel(isolated))*0.25;   % 1x to 1.25x the radius
        p.XData(isolated) = mean(x_lim) + rX*r_r.*cos(th_r);
        p.YData(isolated) = mean(y_lim) + rY*r_r.*sin(th_r);
    end

    % Nodes, redrawn as scatter so they can be transparent and edgeless, which
    % GraphPlot markers cannot be. 
    [~, draw_order] = sort(degn(:),'ascend');
    scatter(ax, p.XData(draw_order), p.YData(draw_order), ...
        marker_size(draw_order).^2, degn(draw_order), 'filled', ...
        'MarkerFaceAlpha', node_face_alpha, 'MarkerEdgeColor','none');

    colormap(ax, hot);
    clim(ax, degree_clim);
    if s == n_sessions
        cb = colorbar(ax);
        cb.Label.String = 'Normalized node degree';
    end

    axis(ax,'equal'); axis(ax,'off');
    title(ax, session_labels{s});
end
sgtitle(sprintf('Functional connectivity graphs (%s)',xcov_label));

% --- normalized degree per session ---
figure('Color','w','Position',[100 100 600 400]);
hold on
for s = 1:n_sessions
    d = degree_norm_sess{s};
    swarm_x = s + 0.12*randn(numel(d),1);
    scatter(swarm_x, d, 8, [0.7 0.7 0.7], 'filled', 'MarkerFaceAlpha',0.5);
    plot(s + [-0.25 0.25], [mean(d) mean(d)], '-','Color',col_pos,'LineWidth',2);
end
xticks(1:n_sessions); xticklabels(session_labels);
xlim([0.5 n_sessions+0.5]);
ylabel('Normalized node degree');
title('Degree centrality per session');
box off

%% 7. Within- vs between-ensemble connectivity
% Group units by their discrete ensemble label and
% ask whether pairs inside an ensemble connect differently from pairs across
% ensembles.
%
% The metric is connection probability, n_connected / n_possible: how often
% pairs connect. n_possible is the count of distinct pairs available - 
% n_i*(n_i-1)/2 within an ensemble, n_i*n_j between two.

within_conn_prob  = nan(n_sessions, n_ensembles);
between_conn_prob = nan(n_sessions, n_ensembles, n_ensembles);

for s = 1:n_sessions
    ens  = ensemble_id_sess{s};
    M    = abs(adjacency_sess{s});

    keep = ens > 0;
    ens  = ens(keep);
    M    = M(keep,keep);

    for gi = 1:n_ensembles
        for gj = gi:n_ensembles
            idx_i = find(ens == gi);
            idx_j = find(ens == gj);
            sub   = M(idx_i, idx_j);

            if gi == gj
                vals       = sub(triu(true(size(sub)),1));
                n_possible = numel(idx_i)*(numel(idx_i)-1)/2;
            else
                vals       = sub(:);
                n_possible = numel(idx_i)*numel(idx_j);
            end
            if n_possible == 0
                continue
            end

            cp = nnz(vals > 0)/n_possible;

            if gi == gj
                within_conn_prob(s,gi) = cp;
            else
                between_conn_prob(s,gi,gj) = cp;
                between_conn_prob(s,gj,gi) = cp;
            end
        end
    end
end

[gi_pairs, gj_pairs] = find(triu(true(n_ensembles),1));

mean_within  = mean(within_conn_prob, 2, 'omitnan');
mean_between = nan(n_sessions,1);
for s = 1:n_sessions
    vals = nan(numel(gi_pairs),1);
    for p = 1:numel(gi_pairs)
        vals(p) = between_conn_prob(s, gi_pairs(p), gj_pairs(p));
    end
    mean_between(s) = mean(vals,'omitnan');
end

figure('Color','w','Position',[100 100 600 400]);
hold on
plot(1:n_sessions, mean_within, 'o-','Color',[0.2 0.4 0.8],'LineWidth',1.5);
plot(1:n_sessions, mean_between,'o-','Color',[0.6 0.6 0.6],'LineWidth',1.5);
xticks(1:n_sessions); xticklabels(session_labels);
xlim([0.5 n_sessions+0.5]);
yl_all = [mean_within; mean_between];
yl_pad = max(yl_all) - min(yl_all);
ylim([min(yl_all) - 0.15*yl_pad, max(yl_all) + 0.35*yl_pad]);
ylabel('Connection probability');
legend({'within-ensemble','between-ensemble'},'Box','off','Location','northeast');
title('Within- vs between-ensemble connectivity');
box off

%% 8. Unit-wise chord plot
% One node per unit on the circle and one chord per included pair, drawn with a
% line width that grows with the strength of the connection.
%
% Units are ordered around the circle by ensemble, so each ensemble occupies a
% contiguous arc, with a small angular gap between arcs so the groups read as
% groups without needing anything drawn around them. Untuned units are left out.

% Bezier control point for each chord, as a fraction of the SUM of its two
% endpoints - so 0.5 is the midpoint and the chord is a straight line, and
% smaller values bow it inward toward the centre. At 0.35 the bow is gentle:
% enough to separate chords that share an endpoint, not so much that every
% chord dives through the middle and the figure becomes a knot.
chord_bow = 0.35;
gap_angle = 0.12;   % radians of blank arc between one ensemble and the next
t_bez     = linspace(0,1,40);

% Line width runs over [0.3 2.5] against the strongest connection in the
% session. Normalizing per session rather than across them keeps the weakest
% and strongest chord of each panel at the same two widths, so what the widths
% show is the spread within a session, not its overall level 
lw_range = [0.3 2.5];

% Chord opacity. Within-ensemble chords are drawn solid, which is how they
% come out in the figure this one follows.

alpha_within  = 1;
alpha_between = 0.12;

figure('Color','w','Position',[100 100 min(1700, 560*n_sessions) 460]);
for s = 1:n_sessions
    ax = subplot(1,n_sessions,s);
    hold(ax,'on');

    ens_full = ensemble_id_sess{s};
    tuned    = find(ens_full > 0);
    ens      = ens_full(tuned);
    n_units  = numel(tuned);

    % position in the full unit list -> position among the tuned ones, 0 if the
    % unit is untuned and therefore not drawn
    to_tuned        = zeros(numel(ens_full),1);
    to_tuned(tuned) = 1:n_units;

    if n_units == 0
        axis(ax,'equal'); axis(ax,'off');
        title(ax, sprintf('%s\nno tuned units', session_labels{s}));
        continue
    end

    % Angular position per unit: ensembles in order clockwise from the top,
    % equal arc per unit, and a fixed gap after each ensemble. The gaps come
    % out of the circle, so the units share whatever is left.
    [ens_sorted, node_order] = sort(ens(:));
    grp_present = unique(ens_sorted);
    n_grps      = numel(grp_present);

    arc_per_unit = (2*pi - n_grps*gap_angle)/n_units;
    th_sorted    = zeros(n_units,1);
    cur_ang      = pi/2;
    for gi = 1:n_grps
        idx_g = find(ens_sorted == grp_present(gi));
        for k = 1:numel(idx_g)
            th_sorted(idx_g(k)) = cur_ang;
            cur_ang = cur_ang - arc_per_unit;
        end
        cur_ang = cur_ang - gap_angle;
    end

    % back from sorted order to the unit's own index
    th = zeros(n_units,1);
    th(node_order) = th_sorted;
    ux = cos(th);
    uy = sin(th);

    inc    = find(pair_included{s});
    i1_all = to_tuned(pair_clu1{s}(inc));
    i2_all = to_tuned(pair_clu2{s}(inc));
    w_all  = abs(pair_strength{s}(inc));
    keep   = i1_all > 0 & i2_all > 0;
    i1_all = i1_all(keep);
    i2_all = i2_all(keep);
    w_all  = w_all(keep);

    is_within  = ens(i1_all) == ens(i2_all);
    draw_order = [find(~is_within); find(is_within)];

    w_max = max([w_all; eps]);

    for k = draw_order(:)'
        i1 = i1_all(k);
        i2 = i2_all(k);

        if is_within(k) == 1
            chord_col   = ens_colors(ens(i1),:);
            chord_alpha = alpha_within;
        else
            chord_col   = [0.65 0.65 0.65];
            chord_alpha = alpha_between;
        end
        lw = lw_range(1) + diff(lw_range)*(w_all(k)/w_max);

        cpx = chord_bow*(ux(i1) + ux(i2));
        cpy = chord_bow*(uy(i1) + uy(i2));
        bx  = (1-t_bez).^2*ux(i1) + 2*(1-t_bez).*t_bez*cpx + t_bez.^2*ux(i2);
        by  = (1-t_bez).^2*uy(i1) + 2*(1-t_bez).*t_bez*cpy + t_bez.^2*uy(i2);

        % patch rather than plot: an RGBA colour passed to plot is silently
        % truncated to RGB in some releases, which would draw every chord
        % opaque and bury the figure under the between-ensemble ones.
        patch(ax,'XData',bx,'YData',by,'FaceColor','none', ...
            'EdgeColor',chord_col,'EdgeAlpha',chord_alpha,'LineWidth',lw);
    end

    % nodes
    node_col = zeros(n_units,3);
    for e = 1:n_ensembles
        node_col(ens == e,:) = repmat(ens_colors(e,:), nnz(ens == e), 1);
    end
    scatter(ax, ux, uy, 16, node_col, 'filled', 'MarkerEdgeColor','none');

    % ensemble labels at the angular centre of each arc
    for e = 1:n_ensembles
        if nnz(ens == e) == 0
            continue
        end
        th_e = mean(th(ens == e));
        text(ax, 1.22*cos(th_e), 1.22*sin(th_e), ensemble_labels{e}, ...
            'HorizontalAlignment','center','FontSize',9,'Color',ens_colors(e,:));
    end

    axis(ax,'equal'); axis(ax,'off');
    xlim(ax,[-1.35 1.35]); ylim(ax,[-1.35 1.35]);
    title(ax, session_labels{s});
end
sgtitle(sprintf('Unit-wise connectivity chord plots (%s)',xcov_label));

%% 9. Save
save_output = 1;%flip to 1 to save to local directory

if save_output == 1
    fc_struct = struct;

    % The example pair, which both paths produce.
    fc_struct.pair_unit_ids     = pair_unit_ids;
    fc_struct.pair_xcov_example = Q_pair;
    fc_struct.pair_confid_example = CL_pair;
    fc_struct.pair_peak_lag_ms  = pk_lag_pair;

    % Pair tables exist in full only on the all-pairs path. With a loaded
    % adjacency matrix the only pairs known are the connected ones, recovered
    % from the matrix in Section 6, so the fields that describe rejected pairs
    % are left out rather than saved half-empty.
    fc_struct.run_all_pairs     = run_all_pairs;
    fc_struct.pair_clu1         = pair_clu1;
    fc_struct.pair_clu2         = pair_clu2;
    fc_struct.pair_strength     = pair_strength;
    fc_struct.pair_included     = pair_included;
    if run_all_pairs == 1
        fc_struct.pair_sig      = pair_sig;
        fc_struct.pair_lag      = pair_lag;
        fc_struct.pair_confid   = pair_confid;
    end
    fc_struct.adjacency_sess    = adjacency_sess;
    fc_struct.degree_sess       = degree_sess;
    fc_struct.degree_norm_sess  = degree_norm_sess;
    fc_struct.within_conn_prob  = within_conn_prob;
    fc_struct.between_conn_prob = between_conn_prob;
    fc_struct.session_labels    = session_labels;
    fc_struct.unit_ids_sess     = unit_ids_sess;
    fc_struct.ensemble_labels   = ensemble_labels;

    fc_struct.bin_size         = bin_size;
    fc_struct.max_lag_ms       = max_lag_ms;
    fc_struct.analysis_dur     = analysis_dur;
    fc_struct.smooth_bins      = smooth_bins;
    fc_struct.n_sigma          = n_sigma;
    fc_struct.lag_window_ms    = lag_window_ms;
    fc_struct.exclude_zero_lag = exclude_zero_lag;
    fc_struct.xcov_sign        = xcov_sign;

    if exist(save_dir,'dir') == 0
        mkdir(save_dir);
    end

    file_to_save = fullfile(save_dir,'FC_crosscov_struct.mat');
    save(file_to_save,'fc_struct','-v7.3');
    fprintf('FC struct saved to %s\n',file_to_save);
end
