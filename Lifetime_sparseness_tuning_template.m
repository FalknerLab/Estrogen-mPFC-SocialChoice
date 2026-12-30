% Lifetime_sparseness_tuning_template.m
%
% Single-unit tuning across three behavioral states, computed from spike
% rasters aligned to state onset:
%
%   raster -> smoothed PSTH 
%          -> fold change from baseline -> response AUC
%          -> simplex (triangle) coordinates -> tuning + lifetime sparseness
%
% ----------------------------------------------------------------------------
% INPUTS
% ----------------------------------------------------------------------------
% raster_sess
%   1 x nSessions cell. Each cell is a 1 x nUnits cell. Each of those is a
%   1 x nStates cell of [nEvents_js x nSamples] spike rasters for one unit in
%   one behavioral state: one row per event of that state, binned at
%   raster_fs (1 ms bins here), spanning state_start to state_end relative to
%   state onset. Values are spike counts per bin (0/1 at 1 ms).
%   nSamples must be the same for every unit and state.
%
% unit_ids_sess
%   1 x nSessions cell of [1 x nUnits] numeric cluster IDs. Annotation only.
%
% session_labels, state_labels
%   1 x nSessions / 1 x nStates cell arrays of char. Annotation only.
%
% ----------------------------------------------------------------------------
% OUTPUTS
% ----------------------------------------------------------------------------
% auc_fold_change_sess       1 x nSessions cell, [nUnits x nStates]
%                            mean fold change from baseline over resp_win
% auc_fold_change_norm_sess  1 x nSessions cell, [nUnits x nStates]
%                            the same, L1-normalized -> simplex coordinates
% z_max_abs_sess             1 x nSessions cell, [nUnits x 1]
%                            peak |z| over resp_win; the responsiveness gate
% tuning_sess                1 x nSessions cell, [nUnits x 1]
%                            preferred state, 0 = not responsive
% ls_sess                    1 x nSessions cell, [nUnits x 1]
%                            lifetime sparseness, NaN if the unit failed the
%                            spike-count check
%
% ----------------------------------------------------------------------------
% WHAT IT PLOTS
% ----------------------------------------------------------------------------
% One figure for each unit: its rasters in each state, the PSTHs they average
% to, the fold change from baseline those are converted into, and the point on
% the simplex that the resulting three numbers define. 
%
% ----------------------------------------------------------------------------
% DEPENDENCIES
% ----------------------------------------------------------------------------
%   cbrewer          - colormap helper (MATLAB File Exchange), bundled in
%                      utils/cbrewer and added to the path by this script.
%
% MMA, Falkner Lab
% ----------------------------------------------------------------------------

close all
clearvars

%% 0. Configuration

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

raster_fs    = 1000;          % Hz; 1 ms raster bins
state_start  = -3;            % s; raster window start, rel. to state onset
state_end    = 3;             % s; raster window end
sm_psth      = 500;           % ms; Gaussian smoothing window for the PSTH

% Baseline is the FIRST HALF of the pre-onset window, 
baseline_end = state_start/2; % s; end of the baseline window

% One window serves both the z gate and the fold-change AUC, so the
% responsiveness test and the preference measure are read off the same span.
resp_win     = [-0.5 3];      % s, rel. to state onset
z_thresh     = 3;             % |z| a unit must reach to be called responsive

% Spike-count check. A unit needs > min_spikes_thresh spikes in at least one
% half of the window, in EVERY state. Fold change is a ratio, so a unit with a
% near-empty baseline produces a huge and meaningless AUC; this catches those
% before they enter the LS distribution.
check_min_spikes  = 1;        % 1 - apply; 0 - skip
min_spikes_thresh = 1;

% Which unit the figure is drawn for. The demo input holds a single unit, so
% both are 1; with a fuller raster_sess, point them at the unit you want.
example_sess      = 1;
example_unit_idx  = 1;        % index into raster_sess{example_sess}

% Colors
CT = cell(1,3);
CT{1} = cbrewer('seq','Blues',10,'pchip');
CT{2} = cbrewer('seq','RdPu',10,'pchip');
CT{3} = cbrewer('seq','Greens',10,'pchip');
behav_state_colors = cell2mat(cellfun(@(x) x(7,:), CT, 'UniformOutput', false)');
CT_sparseness = cbrewer('seq','YlOrRd',11,'pchip');   % pale = dense, red = sparse

%% 1. Load inputs
% Demo input: two sessions of one subject, shipped in demo_data/ beside this
% script. Replace this load with your own data in the shape described under
% INPUTS above, or point it at a file of your own with the same variables.
temp = load(fullfile(script_dir,'demo_data','demo_rasters.mat'));

raster_sess    = temp.raster_sess;
unit_ids_sess  = temp.unit_ids_sess;
session_labels = temp.session_labels;
state_labels   = temp.state_labels;
clear temp

% The commented block shows the layout this study used (one master struct per
% recording day, units already filtered by region and firing-rate veto).
%
% root        = '<path to data>';
% temp        = load(fullfile(root,'<date>','master_struct_units_<date>.mat'));
% units       = temp.master_struct.units;
% raster_sess   = { arrayfun(@(u) u.raster_states_CSI(:,1)', units, 'UniformOutput',false) };
% unit_ids_sess = { [units.clus_id] };

if exist('raster_sess','var') == 0
    error('Supply raster_sess, unit_ids_sess, session_labels and state_labels in Section 1.');
end

n_sessions       = numel(raster_sess);
num_behav_states = numel(state_labels);

% Sample-centre times (ms, rel. to onset) and the index windows read off them,
% so that changing state_start/resp_win does not require re-deriving indices.
t_ms      = (state_start*raster_fs + 1) : (state_end*raster_fs);
onset_idx = find(t_ms == 0);
base_idx  = find(t_ms <= baseline_end*raster_fs);
resp_idx  = find(t_ms >= resp_win(1)*raster_fs & t_ms <= resp_win(2)*raster_fs);

%% 2. Per unit: PSTH -> z gate -> fold change -> simplex coords -> tuning -> LS

auc_fold_change_sess      = cell(1,n_sessions);
auc_fold_change_norm_sess = cell(1,n_sessions);
z_max_abs_sess            = cell(1,n_sessions);
tuning_sess               = cell(1,n_sessions);
ls_sess                   = cell(1,n_sessions);

for s = 1:n_sessions

    rasters_u = raster_sess{s};
    n_units   = numel(rasters_u);

    auc_fc      = zeros(n_units,num_behav_states);
    auc_fc_norm = zeros(n_units,num_behav_states);
    z_max_abs   = zeros(n_units,1);
    tuning      = zeros(n_units,1);
    ls          = nan(n_units,1);

    n_caught = 0;

    for i = 1:n_units

        z_max_state   = zeros(1,num_behav_states);
        enough_spikes = 1;

        for j = 1:num_behav_states

            raster = rasters_u{i}{j};

            % Spike-count check, on the raw raster before any smoothing
            if check_min_spikes == 1
                if isempty(raster) == 1
                    enough_spikes = 0;
                else
                    half   = floor(size(raster,2)/2);
                    n_first  = sum(raster(:,1:half),'all');
                    n_second = sum(raster(:,half+1:2*half),'all');
                    if n_first <= min_spikes_thresh && n_second <= min_spikes_thresh
                        enough_spikes = 0;
                    end
                end
            end

            % Trial-averaged PSTH in sp/s, then smoothed
            psth    = mean(raster,1)*raster_fs;
            psth_sm = smoothdata(psth,'gaussian',sm_psth);

            baseline_mean = mean(psth_sm(base_idx));
            baseline_sd   = std(psth_sm(base_idx));

            % Signed z: used only to decide whether the unit responds at all
            psth_sm_z      = (psth_sm - baseline_mean)./baseline_sd;
            z_max_state(j) = max(abs(psth_sm_z(resp_idx)));

            % Fold change: non-negative by construction, which both the
            % simplex and the LS formula require. eps guards a silent unit.
            psth_sm_fc  = psth_sm ./ (baseline_mean + eps);
            auc_fc(i,j) = mean(psth_sm_fc(resp_idx));
        end

        % A unit is responsive if any state drives it past z_thresh
        z_max_abs(i) = max(z_max_state);

        % L1 normalization puts the unit on the 3-state simplex. Note that LS
        % below is scale-free, so this does not change LS at all - it is for
        % plotting and for reading the values as response fractions.
        auc_fc_norm(i,:) = auc_fc(i,:) ./ (sum(auc_fc(i,:)) + eps);

        % Tuning: preferred state, gated on responsiveness. 
        if z_max_abs(i) < z_thresh
            tuning(i) = 0;
        else
            [~,tuning(i)] = max(auc_fc_norm(i,:));
        end

        % Lifetime sparseness (Rolls & Tovee; Vinje & Gallant), normalized so
        % that 0 = equal response to all states and 1 = response to exactly
        % one. LS is only comparable across sessions
        % measured with the same number of states.
        P = auc_fc_norm(i,:);
        if enough_spikes == 1
            ls(i) = (1 - (mean(P)^2)/mean(P.^2)) / (1 - 1/numel(P));
        else
            n_caught = n_caught + 1;
        end
    end

    auc_fold_change_sess{s}      = auc_fc;
    auc_fold_change_norm_sess{s} = auc_fc_norm;
    z_max_abs_sess{s}            = z_max_abs;
    tuning_sess{s}               = tuning;
    ls_sess{s}                   = ls;

    fprintf('%s: %d units, %d responsive (|z| >= %d), %d dropped by spike-count check\n', ...
        session_labels{s}, n_units, sum(tuning > 0), z_thresh, n_caught);
end

%% 3. Simplex geometry
% Vertex st is the corner where the unit responds only to state st. The
% centroid is the uniform-response point. Each state's tuning wedge is the
% quadrilateral vertex -> edge midpoint -> centroid -> other edge midpoint,
% which is exactly the set of points whose largest coordinate is that state.

vert     = eye(num_behav_states);
centroid = ones(1,num_behav_states)/num_behav_states;

draw_simplex = @() draw_simplex_fn(vert,centroid,behav_state_colors,state_labels);

%% 4. Example unit: rasters, PSTH, fold change, position on the simplex

s   = example_sess;
clu = example_unit_idx;

rasters = raster_sess{s}{clu};

% Left column: one raster per state. Right column: the quantities derived from
% them, in the order they are computed.

figure('Color','w','Position',[100 60 900 760]);

% --- per-state rasters ---
for st = 1:num_behav_states
    subplot(num_behav_states,2,2*st-1);
    % Draw the raster: one short vertical tick per spike, at the time bin
    % holding it and centred on its event row. The matrix is taken as
    % logical, so a bin holding two spikes draws one tick.
    % Every tick is drawn in a single plot call: the segments are stacked
    % into one pair of vectors separated by NaN, which breaks the line
    % between them, because one plot call with gaps is far faster than a
    % loop over spikes.
    [ev_idx, bin_idx] = find(logical(rasters{st}));
    ev_idx  = ev_idx(:)';
    bin_idx = bin_idx(:)';
    tick_x = [bin_idx;       bin_idx;       NaN(size(bin_idx))];
    tick_y = [ev_idx - 0.5;  ev_idx + 0.5;  NaN(size(ev_idx))];
    plot(tick_x(:), tick_y(:), '-', ...
        'Color', behav_state_colors(st,:), 'LineWidth', 1);
    hold on
    % Event 1 at the top, counting downwards, which is the usual convention.
    ylim([0 size(rasters{st},1) + 1]);
    set(gca,'YDir','reverse');
    xline(onset_idx,'k--');
    xticks(1 : raster_fs : numel(t_ms));
    xticklabels(state_start:state_end-1);
    ylabel('Events');
    if st == num_behav_states
        xlabel('Time wrt. state onset (s)');
    end
    box off
    set(gca,'fontsize',12);
    title(state_labels{st});
end

% --- PSTH and fold change, all states overlaid ---
for panel = 1:2
    subplot(num_behav_states,2,2*panel);
    for st = 1:num_behav_states
        psth_sm = smoothdata(mean(rasters{st},1)*raster_fs,'gaussian',sm_psth);
        if panel == 1
            y = psth_sm;
        else
            y = psth_sm ./ (mean(psth_sm(base_idx)) + eps);
        end
        plot(1:numel(y), y, 'color', behav_state_colors(st,:), 'LineWidth',1.5);
        hold on
    end
    xline(onset_idx,'k--');
    xticks(1 : raster_fs : numel(t_ms));
    xticklabels(state_start:state_end-1);
    xlabel('Time wrt. state onset (s)');
    if panel == 1
        ylabel('FR (sp/s)');
    else
        ylabel('FR (fold change)');
        yline(1,'k--');
    end
    box off
    set(gca,'fontsize',12);
end

% --- where this unit sits on the simplex ---
subplot(num_behav_states,2,2*num_behav_states);
P      = auc_fold_change_norm_sess{s}(clu,:);
ls_clu = ls_sess{s}(clu);
if ~isnan(ls_clu)
    scatter3(P(1),P(2),P(3), 60, 'filled', ...
        'MarkerFaceColor', CT_sparseness(round(ls_clu*10)+1,:), ...
        'MarkerFaceAlpha',0.75,'MarkerEdgeColor','k');
    hold on
end
draw_simplex();
sgtitle(sprintf('Example unit - LS = %0.2f, preferred state = %d', ...
    ls_clu, tuning_sess{s}(clu)));

%% 5. Save
save_output = 1;%flip to 0 to skip writing outputs to disk

if save_output == 1
    ls_struct = struct;
    ls_struct.auc_fold_change_sess      = auc_fold_change_sess;
    ls_struct.auc_fold_change_norm_sess = auc_fold_change_norm_sess;
    ls_struct.z_max_abs_sess            = z_max_abs_sess;
    ls_struct.tuning_sess               = tuning_sess;
    ls_struct.ls_sess                   = ls_sess;
    ls_struct.unit_ids_sess             = unit_ids_sess;
    ls_struct.session_labels            = session_labels;
    ls_struct.state_labels              = state_labels;
    ls_struct.state_start               = state_start;
    ls_struct.state_end                 = state_end;
    ls_struct.sm_psth                   = sm_psth;
    ls_struct.baseline_end              = baseline_end;
    ls_struct.resp_win                  = resp_win;
    ls_struct.z_thresh                  = z_thresh;
    ls_struct.check_min_spikes          = check_min_spikes;
    ls_struct.min_spikes_thresh         = min_spikes_thresh;

    if exist(save_dir,'dir') == 0
        mkdir(save_dir);
    end

    file_to_save = fullfile(save_dir,'lifetime_sparseness_struct.mat');
    save(file_to_save,'ls_struct');
    fprintf('LS struct saved to %s\n',file_to_save);
end

%% Local functions

function draw_simplex_fn(vert,centroid,state_colors,state_labels)
% Shade one tuning wedge per state, draw the simplex edges, label the vertices.

n = size(vert,1);

for st = 1:n
    nx  = mod(st,n) + 1;
    pv  = mod(st-2,n) + 1;
    quad = [vert(st,:); (vert(st,:)+vert(nx,:))/2; centroid; (vert(st,:)+vert(pv,:))/2];
    patch(quad(:,1),quad(:,2),quad(:,3), state_colors(st,:), ...
        'FaceAlpha',0.35,'EdgeColor','none');
    hold on
end

for st = 1:n
    nx = mod(st,n) + 1;
    plot3([vert(st,1) vert(nx,1)],[vert(st,2) vert(nx,2)],[vert(st,3) vert(nx,3)], ...
        'k-','LineWidth',1.5);
end

axis equal
axis off
view([1 1 1]);   % looks down the (1,1,1) diagonal, so the centroid sits at the
                 % centre of the drawn triangle and the three wedges are
                 % symmetric; view(135,45) is the other projection used

% Vertex labels, placed after the view is set so that each one can be aligned
% by where it actually falls on screen. Centering every label instead puts the
% two lower ones half over the triangle and half over each other.
ax      = gca;
viewdir = ax.CameraTarget - ax.CameraPosition;
viewdir = viewdir/norm(viewdir);
rgt     = cross(viewdir, ax.CameraUpVector);
rgt     = rgt/norm(rgt);
upp     = cross(rgt, viewdir);           % re-orthogonalised: CameraUpVector
upp     = upp/norm(upp);                 % need not be perpendicular to viewdir

tip_offset = 0.10;
for st = 1:n
    d   = (vert(st,:) - centroid)/norm(vert(st,:) - centroid);
    pos = vert(st,:) + tip_offset*d;

    sx = dot(d, rgt);                    % where the label sits relative to
    sy = dot(d, upp);                    % the vertex, in screen axes
    if sx > 0.25
        ha = 'left';
    elseif sx < -0.25
        ha = 'right';
    else
        ha = 'center';
    end
    if sy > 0.25
        va = 'bottom';
    elseif sy < -0.25
        va = 'top';
    else
        va = 'middle';
    end

    text(pos(1),pos(2),pos(3), state_labels{st}, ...
        'FontSize',12,'FontWeight','bold', ...
        'HorizontalAlignment',ha,'VerticalAlignment',va);
end
end
