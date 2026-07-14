%% Code information
% Authors:
%   Jiangling Liu^1, Xi Chen^1, Xuhong Liao^1,2,*
%
% Affiliations:
%   1 School of Systems Science, Beijing Normal University,
%     Beijing 100875, China.
%   2 Beijing Key Laboratory of Brain Imaging and Connectomics,
%     Beijing Normal University, Beijing 100875, China.
%
% Corresponding author:
%   Xuhong Liao, Ph.D.
%   School of Systems Science, Beijing Normal University, China.
%   Tel: +86-10-5880-7083
%   E-mail: liaoxuhong@bnu.edu.cn

%% Propagation pattern clustering validation
% This script evaluates clustering solutions for propagation shortest-path
% profiles using multiple clustering methods and validation metrics.
%
% Required input variable:
%   - shortest_paths : 998 x 998 directed shortest-path matrix
%
% Main outputs:
%   - sil_kmeans, ch_kmeans, db_kmeans
%   - sil_hier,   ch_hier,   db_hier
%   - sil_spec,   ch_spec,   db_spec
%   - sil_med,    ch_med,    db_med
%   - idx_kmeans_2, idx_hier_2, idx_spec_2, idx_med_2
%
% Notes:
%   The final validation figure shows K-means, hierarchical clustering,
%   and K-medoids, consistent with the original figure code. Spectral
%   clustering is still computed and stored but is not shown in the final
%   three-panel figure.

%% Prepare clustering input
load('path\shortest_paths.mat');
% Each row represents the shortest-path profile from one source node to all
% target nodes.
normMatrix = shortest_paths;

% Set the range of cluster numbers

kRange = 2:10;
nK = length(kRange);

%% Initialize validation metrics

% K-means
sil_kmeans = zeros(nK, 1);
ch_kmeans  = zeros(nK, 1);
db_kmeans  = zeros(nK, 1);

% Hierarchical clustering
sil_hier = zeros(nK, 1);
ch_hier  = zeros(nK, 1);
db_hier  = zeros(nK, 1);

% Spectral clustering
sil_spec = zeros(nK, 1);
ch_spec  = zeros(nK, 1);
db_spec  = zeros(nK, 1);

% K-medoids
sil_med = zeros(nK, 1);
ch_med  = zeros(nK, 1);
db_med  = zeros(nK, 1);

% Precompute hierarchical clustering linkage

Z = linkage(normMatrix, 'ward');

% Main clustering loop

for i = 1:nK

    k = kRange(i);

    fprintf('\n===== k = %d =====\n', k);

    % K-means clustering

    idx_kmeans = kmeans(normMatrix, k, ...
        'Distance', 'correlation', ...
        'Replicates', 20, ...
        'MaxIter', 1000);

    sil_kmeans(i) = mean(silhouette(normMatrix, idx_kmeans));

    eva_ch = evalclusters(normMatrix, idx_kmeans, 'CalinskiHarabasz');
    eva_db = evalclusters(normMatrix, idx_kmeans, 'DaviesBouldin');

    ch_kmeans(i) = eva_ch.CriterionValues;
    db_kmeans(i) = eva_db.CriterionValues;

    % Hierarchical clustering

    idx_hier = cluster(Z, 'maxclust', k);

    sil_hier(i) = mean(silhouette(normMatrix, idx_hier));

    eva_ch = evalclusters(normMatrix, idx_hier, 'CalinskiHarabasz');
    eva_db = evalclusters(normMatrix, idx_hier, 'DaviesBouldin');

    ch_hier(i) = eva_ch.CriterionValues;
    db_hier(i) = eva_db.CriterionValues;

    % K-medoids clustering

    idx_med = kmedoids(normMatrix, k, ...
        'Distance', 'correlation', ...
        'Replicates', 20);

    sil_med(i) = mean(silhouette(normMatrix, idx_med));

    eva_ch = evalclusters(normMatrix, idx_med, 'CalinskiHarabasz');
    eva_db = evalclusters(normMatrix, idx_med, 'DaviesBouldin');

    ch_med(i) = eva_ch.CriterionValues;
    db_med(i) = eva_db.CriterionValues;

    % Store k = 2 clustering labels

    if k == 2
        idx_kmeans_2 = idx_kmeans;
        idx_hier_2   = idx_hier;
        idx_spec_2   = idx_spec;
        idx_med_2    = idx_med;
    end

    % Print validation results

    fprintf('K-means     | Sil = %.4f | CH = %.2f | DB = %.4f\n', ...
        sil_kmeans(i), ch_kmeans(i), db_kmeans(i));

    fprintf('Hierarchical| Sil = %.4f | CH = %.2f | DB = %.4f\n', ...
        sil_hier(i), ch_hier(i), db_hier(i));

    fprintf('Spectral    | Sil = %.4f | CH = %.2f | DB = %.4f\n', ...
        sil_spec(i), ch_spec(i), db_spec(i));

    fprintf('K-medoids   | Sil = %.4f | CH = %.2f | DB = %.4f\n', ...
        sil_med(i), ch_med(i), db_med(i));
end

%% Plot clustering validation metrics

% Unified figure parameters
single_panel_w = 3.0;              % Width of each panel in inches
panel_h        = 2.4;              % Figure height in inches
panel_w        = single_panel_w * 3.1;

axis_fs   = 10;
label_fs  = 12;
legend_fs = 9;
panel_fs  = 14;

axis_w    = 1.2;
line_w    = 1.5;
marker_sz = 4;

out_name = 'Propagation_pattern_clustering';

% Use MATLAB default color order

tmp_fig = figure('Visible', 'off');
tmp_ax  = axes(tmp_fig);
colors  = tmp_ax.ColorOrder;
close(tmp_fig);

col_kmeans = colors(1, :);
col_hier   = colors(2, :);
col_med    = colors(3, :);

%% Create figure

fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, panel_w, panel_h]);

t = tiledlayout(fig, 1, 3, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

% A. Silhouette coefficient

ax1 = nexttile(t, 1);
hold(ax1, 'on');

h1 = plot(ax1, kRange, sil_kmeans, '-o', ...
    'Color', col_kmeans, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

h2 = plot(ax1, kRange, sil_hier, '-s', ...
    'Color', col_hier, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

h3 = plot(ax1, kRange, sil_med, '-^', ...
    'Color', col_med, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

xline(ax1, 2, '--', ...
    'LineWidth', 1.2, ...
    'Color', [0 0 0], ...
    'HandleVisibility', 'off');

set(ax1, 'FontSize', axis_fs, ...
    'LineWidth', axis_w, ...
    'TickDir', 'out', ...
    'TickLength', [0.015 0.015], ...
    'Box', 'off', ...
    'Layer', 'top');

xlabel(ax1, 'Number of clusters \itk\rm', ...
    'FontSize', label_fs, ...
    'Interpreter', 'tex');

ylabel(ax1, 'Silhouette coefficient', ...
    'FontSize', label_fs);

xlim(ax1, [1 10]);
ylim(ax1, [0.2 0.6]);
set(ax1, 'XTick', kRange);

text(ax1, 0.02, 0.96, 'A', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontSize', panel_fs, ...
    'FontWeight', 'bold');

lgd = legend(ax1, [h1 h2 h3], ...
    {'K-means', 'Hierarchical', 'K-medoids'}, ...
    'Box', 'off', ...
    'FontSize', legend_fs, ...
    'Location', 'northeast');

lgd.ItemTokenSize = [10 6];

% B. Calinski-Harabasz index

ax2 = nexttile(t, 2);
hold(ax2, 'on');

plot(ax2, kRange, ch_kmeans, '-o', ...
    'Color', col_kmeans, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

plot(ax2, kRange, ch_hier, '-s', ...
    'Color', col_hier, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

plot(ax2, kRange, ch_med, '-^', ...
    'Color', col_med, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

xline(ax2, 2, '--', ...
    'LineWidth', 1.2, ...
    'Color', [0 0 0], ...
    'HandleVisibility', 'off');

set(ax2, 'FontSize', axis_fs, ...
    'LineWidth', axis_w, ...
    'TickDir', 'out', ...
    'TickLength', [0.015 0.015], ...
    'Box', 'off', ...
    'Layer', 'top');

xlabel(ax2, 'Number of clusters \itk\rm', ...
    'FontSize', label_fs, ...
    'Interpreter', 'tex');

ylabel(ax2, 'CH index', ...
    'FontSize', label_fs);

xlim(ax2, [1 10]);
set(ax2, 'XTick', kRange);

text(ax2, 0.02, 0.96, 'B', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontSize', panel_fs, ...
    'FontWeight', 'bold');

% C. Davies-Bouldin index

ax3 = nexttile(t, 3);
hold(ax3, 'on');

plot(ax3, kRange, db_kmeans, '-o', ...
    'Color', col_kmeans, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

plot(ax3, kRange, db_hier, '-s', ...
    'Color', col_hier, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

plot(ax3, kRange, db_med, '-^', ...
    'Color', col_med, ...
    'LineWidth', line_w, ...
    'MarkerSize', marker_sz);

xline(ax3, 2, '--', ...
    'LineWidth', 1.2, ...
    'Color', [0 0 0], ...
    'HandleVisibility', 'off');

set(ax3, 'FontSize', axis_fs, ...
    'LineWidth', axis_w, ...
    'TickDir', 'out', ...
    'TickLength', [0.015 0.015], ...
    'Box', 'off', ...
    'Layer', 'top');

xlabel(ax3, 'Number of clusters \itk\rm', ...
    'FontSize', label_fs, ...
    'Interpreter', 'tex');

ylabel(ax3, 'DB index', ...
    'FontSize', label_fs);

xlim(ax3, [1 10]);
ylim(ax3, [1.2 2.2]);
set(ax3, 'XTick', kRange);

text(ax3, 0.02, 0.96, 'C', ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FontSize', panel_fs, ...
    'FontWeight', 'bold');

%% Export figure files

% exportgraphics(fig, [out_name '.pdf'], ...
%     'ContentType', 'vector', ...
%     'BackgroundColor', 'white');
% 
% exportgraphics(fig, [out_name '.tif'], ...
%     'Resolution', 600, ...
%     'BackgroundColor', 'white');
