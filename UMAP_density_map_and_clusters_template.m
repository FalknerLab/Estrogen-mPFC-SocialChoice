% UMAP_density_map_and_clusters_template.m
%
% Embed preprocessed behavioral features into a 2D UMAP manifold, build a
% smoothed occupancy/density map over that manifold, and overlay the
% boundaries of the behavioral clusters.
%
% ----------------------------------------------------------------------------
% INPUTS
% ----------------------------------------------------------------------------
% features_sess_preprocessed
%   1 x nSessions cell array. Each cell is an [nFrames_s x nFeatures] double
%   matrix of preprocessed behavioral features for one recording session of
%   one subject. Rows are video frames in acquisition order, columns are
%   features. nFeatures must be identical across all cells; nFrames_s may
%   differ. Must contain no NaN/Inf (gaps already interpolated upstream).
%
%   Preprocessing assumed to have already been applied per session:
%     - per-feature outlier rejection
%     - temporal smoothing (Gaussian, 0.25 s window)
%     - linear-then-nearest interpolation over NaNs
%   Features are in native physical units at this point (px, px/s, deg, etc.),
%   NOT yet z-scored. The z-scoring happens in this script (Section 2), because
%   the normalization has to be pooled across all sessions being compared.
%
% feature_names
%   1 x nFeatures cell array of char. Column labels for the matrices above.
%   Used only for annotation.
%
% umap_template_file
%   Char path to a .mat file holding a previously fit `umap` object, or '' to
%   fit a fresh embedding. Supplying a template projects the data into an
%   existing manifold so that embeddings are directly comparable across
%   subjects and sessions. Leave empty only when defining a new manifold.
%
% feature_zscore_mean, feature_zscore_sd   (optional, but see below)
%   1 x nFeatures each. The per-feature mean and SD, pooled across all mice
%   and sessions that were used to compute the template manifold. Supply them
%   whenever umap_template_file is non-empty: normalizing differently from the
%   template misplaces frames in the embedding. Omit them only when fitting fresh, 
%   in which case Section 2 computes them from the frames supplied.
%
% voronoi_vx, voronoi_vy   (optional)
%   [2 x nEdges] each. Endpoints of the master cluster boundaries in manifold
%   coordinates, obtained using density-based clustering of pooled data after
%   importance-sampling.
%   When supplied they are drawn over the density maps, so every session projected
%   into the manifold is divided by one fixed set of clusters. Without them the
%   boundaries are derived from this embedding's own DBSCAN labels instead.
%
% session_labels   (optional)
%   1 x nSessions cell array of char; titles for the per-session panels.
%
% ----------------------------------------------------------------------------
% OUTPUTS
% ----------------------------------------------------------------------------
% reduction    [nFramesTotal x 2]  2D UMAP coordinates, rows aligned to the
%                                  row-wise concatenation of the input cells
% clusterIds   [nFramesTotal x 1]  DBSCAN cluster label per frame; 0 = noise
% densityMap   [nBins x nBins]     smoothed occupancy map over ALL frames
%                                  pooled, normalized to % of frames; it also
%                                  defines the shared bin grid the per-session
%                                  maps are computed on
% xEdges,yEdges                    bin edges defining the density map grid
% densityMap_sess  1 x nSessions cell; the map computed per session on that
%                  SAME grid, each normalized to % of that session's own frames
%                  so that sessions of different lengths are comparable. These
%                  are what Section 4 plots
%
% ----------------------------------------------------------------------------
% DEPENDENCIES
% ----------------------------------------------------------------------------
%   MATLAB Curve Fitting Toolbox
%                             - required by run_umap, not called directly by
%                               this script. Needed only to run this template;
%                               no other script in this folder uses it.
%   run_umap                  - UMAP for MATLAB (Meehan, Meehan & Moore,
%                               Herzenberg Lab, Stanford; MATLAB File Exchange
%                               "Uniform Manifold Approximation and Projection
%                               (UMAP)"). Not redistributed here.
%                               NOTE: on its first run it downloads supporting
%                               files into <userpath>/run_umap/examples, so the
%                               first run needs an internet connection.
%   createUMAPDensityMap      - included in this repository, under utils/
%   visualizeDBSCANClusters   - included in this repository, under utils/
%   magma                     - colormap (MATLAB File Exchange), bundled in
%                               utils/magma and added to the path by this
%                               script. Nothing to install.
%   cbrewer                   - colormap helper (MATLAB File Exchange),
%                               bundled in utils/cbrewer and added to the
%                               path by this script. This script does not
%                               call it; run_umap may.
%
% MMA, Falkner Lab
% ----------------------------------------------------------------------------

close all
clearvars

%% 0. Configuration
% Local directory that outputs from this script are written to (Section 5).
% Set an explicit path to send outputs elsewhere.

% Outputs are written to a demo_output/ folder beside this script, so repeated
% runs do not scatter .mat files into whatever folder MATLAB happens to be in
% (run() changes the working directory to the script's folder, pwd does not).
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir) == 1
    script_dir = pwd;   % running section-by-section from the editor
end
save_dir = fullfile(script_dir,'demo_output');
% save_dir = '<path to output folder>';

% Helper functions and bundled colormaps shipped with this repository.
% run_umap is the one dependency NOT redistributed here: install it and put
% it on the path separately -- see DEPENDENCIES in the header.
addpath(fullfile(script_dir,'utils'));
addpath(fullfile(script_dir,'utils','cbrewer'));
addpath(fullfile(script_dir,'utils','magma'));

%% 1. Load inputs
% Replace this section with however your preprocessed features are stored.
% The only requirement is that it populates the three variables documented
% above. The commented block shows the layout this study used.

% root                = '<path to data>';
% subject_dir         = fullfile(root,'<subject folder>');
% temp                = load(fullfile(subject_dir,'sessionwise_preprocessed_features.mat'));
% features_sess_preprocessed = temp.features_sess_preprocessed;
% temp                = load(fullfile(subject_dir,'Feature_names.mat'));
% feature_names       = temp.feature_names;
% umap_template_file  = fullfile(root,'UMAP_template.mat');

% DEMO DATA. Runs out of the box on the small dataset shipped in demo_data/
% (two sessions of one subject). Delete or comment
% out this block and uncomment the one above to run on your own data.
script_dir = fileparts(mfilename('fullpath'));
temp = load(fullfile(script_dir,'demo_data','demo_umap_features.mat'));
features_sess_preprocessed = temp.features_sess_preprocessed;
feature_names              = temp.feature_names;
session_labels             = temp.session_labels;

% Everything below is OPTIONAL. Each is read only if the file carries it, so a
% features-only file runs too: without a template the script fits a fresh
% manifold, without the constants it z-scores the sessions in hand, and without
% the boundaries it derives them from this embedding's own clusters. That is
% the path to use on a dataset other than this study's.
umap_template_file  = '';
feature_zscore_mean = [];
feature_zscore_sd   = [];
voronoi_vx          = [];
voronoi_vy          = [];
if isfield(temp,'umap_template_file') == 1
    % Stored as a bare file name and resolved here, so the demo input is not
    % tied to the machine it was built on.
    umap_template_file = temp.umap_template_file;
    if isempty(umap_template_file) == 0 && exist(umap_template_file,'file') == 0
        umap_template_file = fullfile(script_dir,'demo_data',umap_template_file);
    end
    if isempty(umap_template_file) == 0 && exist(umap_template_file,'file') == 0
        error(['Template manifold not found in demo_data: %s\n' ...
               'Set umap_template_file to '''' to fit a fresh manifold instead.'], ...
               umap_template_file);
    end
end
if isfield(temp,'feature_zscore_mean') == 1
    feature_zscore_mean = temp.feature_zscore_mean;
    feature_zscore_sd   = temp.feature_zscore_sd;
end
if isfield(temp,'voronoi_vx') == 1
    voronoi_vx = temp.voronoi_vx;
    voronoi_vy = temp.voronoi_vy;
end
clear temp

if exist('features_sess_preprocessed','var') == 0
    error('Supply features_sess_preprocessed, feature_names and umap_template_file in Section 1.');
end

%% 2. Pool frames across sessions and z-score
% Normalization is pooled: one mean and one SD per feature, applied to every
% frame of every session. Z-scoring each session separately would remove
% exactly the across-session differences in behavior that the manifold is meant
% to expose, because every session would be forced to the same per-feature mean.
%
% WHICH constants to pool over depends on what Section 3 does:
%
%   Fitting a fresh manifold (umap_template_file == ''): compute them from the
%   frames being embedded. That is what the fallback below does.
%
%   Projecting into an existing manifold: Supply feature_zscore_mean and
%   feature_zscore_sd in that case. For this study they were pooled over every
%   frame of every session of the subjects the manifold was built from.

n_sessions = numel(features_sess_preprocessed);

features_collated = [];
session_id        = [];   % which session each pooled frame came from
for s = 1:n_sessions
    features_collated = [features_collated; features_sess_preprocessed{s}];
    session_id        = [session_id; s*ones(size(features_sess_preprocessed{s},1),1)];
end

if exist('feature_zscore_mean','var') == 1 && isempty(feature_zscore_mean) == 0
    mean_features_collated = feature_zscore_mean(:)';
    SD_features_collated   = feature_zscore_sd(:)';
    zscore_source          = 'supplied (template manifold constants)';
    if numel(mean_features_collated) ~= size(features_collated,2)
        error('feature_zscore_mean has %d entries but the features have %d columns.', ...
            numel(mean_features_collated), size(features_collated,2));
    end
else
    mean_features_collated = mean(features_collated,1);
    SD_features_collated   = std(features_collated,0,1);
    zscore_source          = 'computed from the frames supplied here';
end

zscore_features_collated = (features_collated - mean_features_collated)./SD_features_collated;

fprintf('Pooled %d frames x %d features across %d sessions\n', ...
    size(zscore_features_collated,1), size(zscore_features_collated,2), n_sessions);
for s = 1:n_sessions
    fprintf('  session %d: %d frames\n', s, sum(session_id == s));
end
fprintf('z-score constants: %s\n', zscore_source);

%% 3. Embed into the 2D UMAP manifold
% cluster_detail sets the DBSCAN granularity run_umap applies to the embedding.
% 'medium' was used for the results reported here; 'low'/'high' give coarser /
% finer parcellations of the same manifold.

cluster_detail = 'medium';
umap_data      = zscore_features_collated;

if isempty(umap_template_file) == 1
    % Fit a new manifold. Only do this when defining the reference manifold.
    [reduction,umap,clusterIds,extras] = run_umap(umap_data, ...
        'cluster_output','graphic', ...
        'cluster_detail',cluster_detail);
else
    % Project into an existing manifold so embeddings are comparable across
    % subjects/sessions. 'randomize',false keeps the projection deterministic.
    [reduction,umap,clusterIds,extras] = run_umap(umap_data, ...
        'cluster_output','graphic', ...
        'cluster_detail',cluster_detail, ...
        'template_file',umap_template_file, ...
        'randomize',false);
end
grid off

% run_umap returns the labels as a ROW vector when it fits a fresh manifold.
% Force a column orientation for future processing and compatibility -- left as
% a row it broadcasts against session_id [nFrames x 1] into an nFrames x
% nFrames logical, which then fails as an index in Section 4.
clusterIds = clusterIds(:);

%% 4. Per-session density maps with cluster boundaries overlaid
% Frames are binned into a 2D histogram over the manifold and smoothed with an
% isotropic Gaussian, giving an occupancy map: high values are regions of
% behavioral space the animal spent many frames in. One map is drawn per
% session, on a shared grid and with shared boundaries, so sessions can be
% compared directly.
%
% Note on noise labels: run_umap returns 0 for unclustered/noise frames,
% whereas visualizeDBSCANClusters treats -1 as noise. The zeros are dropped
% before the labels are passed in to visualizeDBSCANClusters.

num_bins            = 100;         % bins per axis
sigma_gaussian      = 3.5;         % smoothing SD, in bins
boundary_line_width = 2;
boundary_method     = 'voronoi';   % 'voronoi' | 'alphashape' | 'convex'

% Where the cluster boundaries come from.
%   1 = draw the MASTER boundaries supplied in voronoi_vx / voronoi_vy. Use
%       this whenever frames were projected into an existing manifold 
%       (obtained from importance sampling of data pooled across mice): the
%       parcellation is now identical across every subject and session 
%       projected into it, and keeps one fixed cluster numbering. 
%   0 = derive boundaries from the DBSCAN labels of THIS embedding. Use at
%       the importance sampling stage.
use_master_boundaries = 1;
if exist('voronoi_vx','var') == 0 || isempty(voronoi_vx) == 1
    use_master_boundaries = 0;
end

% run_umap labels unclustered frames 0; this is what drops them, at the point
% they are passed to visualizeDBSCANClusters below.
is_clustered = clusterIds > 0;

% The bin grid is computed once from ALL frames and then reused for every
% session, so the maps below share one coordinate system and are comparable.
% createUMAPDensityMap returns smoothed frame COUNTS; each map is converted to
% the percentage of ITS OWN session's frames, which is what makes sessions of
% different lengths comparable. Values sum to ~100 over the grid (slightly
% under, because the Gaussian kernel is truncated at the grid edges).

[densityMap, xEdges, yEdges] = createUMAPDensityMap(reduction, ...
    'NumBins',num_bins, ...
    'SigmaGaussian',sigma_gaussian, ...
    'PlotResult',false, ...
    'OverlayFrames',false, ...
    'umapReduction_for_edges',reduction);

densityMap = densityMap*100/size(reduction,1);   % counts -> % of frames

xCenters = (xEdges(1:end-1) + xEdges(2:end))/2;
yCenters = (yEdges(1:end-1) + yEdges(2:end))/2;

% --- one map per session, on the shared grid --------------------------------
densityMap_sess = cell(1,n_sessions);
for s = 1:n_sessions
    red_s = reduction(session_id == s, :);
    [dm_s, ~, ~] = createUMAPDensityMap(red_s, ...
        'NumBins',num_bins, ...
        'SigmaGaussian',sigma_gaussian, ...
        'PlotResult',false, ...
        'OverlayFrames',false, ...
        'umapReduction_for_edges',reduction);   % shared grid, not per-session
    densityMap_sess{s} = dm_s*100/size(red_s,1);
end

% One color scale across sessions, otherwise each panel is normalized to its
% own peak and the comparison the figure is for cannot be made by eye.
clim_max = max(cellfun(@(m) max(m(:)), densityMap_sess));

figure();
for s = 1:n_sessions
    subplot(1,n_sessions,s);
    imagesc(xCenters, yCenters, densityMap_sess{s}');
    axis xy
    colormap(magma);
    caxis([0 clim_max]);
    hold on
    if use_master_boundaries == 1
        plot(voronoi_vx, voronoi_vy, 'w-', 'LineWidth', boundary_line_width);
    else
        in_s           = session_id == s & is_clustered;
        visualizeDBSCANClusters(densityMap_sess{s}, reduction(in_s,:), clusterIds(in_s), ...
            xEdges, yEdges, ...
            'BoundaryMethod',boundary_method, ...
            'LineWidth',boundary_line_width, ...
            'OverlayFrames',false);
    end
    if exist('session_labels','var') == 1 && numel(session_labels) >= s
        title(sprintf('%s (%d frames)', session_labels{s}, sum(session_id == s)));
    else
        title(sprintf('session %d (%d frames)', s, sum(session_id == s)));
    end
    xlabel('UMAP dimension 1');
    ylabel('UMAP dimension 2');
end
cb = colorbar;
cb.Label.String = '% of frames';
set(gcf,'Position',[100 300 420*n_sessions 400]);

%% 5. Save
save_output = 1;%flip to 0 to skip writing outputs to disk

if save_output == 1
    umap_struct = struct;
    umap_struct.reduction              = reduction;
    umap_struct.umap                   = umap;
    umap_struct.clusterIds             = clusterIds;
    umap_struct.clusterDetail          = cluster_detail;
    umap_struct.session_id             = session_id;
    umap_struct.feature_names          = feature_names;
    umap_struct.mean_features_collated = mean_features_collated;
    umap_struct.SD_features_collated   = SD_features_collated;
    umap_struct.num_bins               = num_bins;
    umap_struct.sigma_gaussian         = sigma_gaussian;
    umap_struct.zscore_source          = zscore_source;
    umap_struct.densityMap             = densityMap;
    umap_struct.xEdges                 = xEdges;
    umap_struct.yEdges                 = yEdges;
    umap_struct.use_master_boundaries  = use_master_boundaries;
    umap_struct.densityMap_sess        = densityMap_sess;

    if exist(save_dir,'dir') == 0
        mkdir(save_dir);
    end

    file_to_save = fullfile(save_dir,'UMAP_struct.mat');
    save(file_to_save,'umap_struct');
    fprintf('UMAP struct saved to %s\n',file_to_save);
end
