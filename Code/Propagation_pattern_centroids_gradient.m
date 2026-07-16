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

%% Propagation pattern centroids and their relation to the functional gradient
% This script computes the centroid profile for each propagation-pattern
% cluster and examines its relationship with the principal functional
% gradient.
%
% Required input variables:
%   - normMatrix    : 998 x 998 shortest-path profile matrix
%   - idx_kmeans_2  : 998 x 1 K-means cluster labels for k = 2
%   - hierarchy_index : 998 x 1 principal functional gradient
%
% Required external script:
%   - Schaefer1000_7_functional_system_read.m
%
% Variables expected from Scheafer1000_7_read.m:
%   - Networks7_idx_Scheafer1000 : 998 x 1 functional system labels
%   - colors7                    : 7 x 3 RGB color matrix
%
% Main output variables:
%   - cluster_col_means
%   - pattern_1
%   - pattern_2
%   - pattern_1_schaefer1000
%   - pattern_2_schaefer1000

%% Compute the centroid profile of each propagation-pattern cluster

nCols = size(normMatrix, 2);
cluster_col_means = zeros(2, nCols);

for c = 1:2
    rows_c = (idx_kmeans_2 == c);
    cluster_col_means(c, :) = mean(normMatrix(rows_c, :), 1);
end

%% Extract propagation pattern 1 and pattern 2

pattern_1 = cluster_col_means(1, :)';
pattern_2 = cluster_col_means(2, :)';

%% Reinsert removed parcels for Schaefer-1000 visualization

% Parcels 555 and 908 were removed in the main 998-node analysis.
% Insert zeros at these two positions to restore the vector to the
% Schaefer-1000 space for visualization.

pattern_1_schaefer1000 = [ ...
    pattern_1(1:554); ...
    0; ...
    pattern_1(555:907); ...
    0; ...
    pattern_1(908:end)];

pattern_2_schaefer1000 = [ ...
    pattern_2(1:554); ...
    0; ...
    pattern_2(555:907); ...
    0; ...
    pattern_2(908:end)];

%% Read Schaefer-1000 7-network system labels

run('path\Schaefer1000_7_functional_system_read.m')

%% Prepare the functional gradient

% The principal functional gradient should be computed before running this
% script, for example using compute_principal_functional_gradient.m.
functional_connect_hierarchy = hierarchy_index(:);

%% Relationship between propagation pattern 2 and the functional gradient

clc

unique_systems_name = {'FPN', 'DMN', 'DAN', ...
                       'LIM', 'VAN', 'SOM', 'VIS'};

x = double(pattern_2(:));
y = double(functional_connect_hierarchy(:));
system_idx = Networks7_idx_Scheafer1000(:);

if numel(x) ~= 998
    error('pattern_2 must have 998 elements.');
end

if numel(y) ~= 998
    error('functional_connect_hierarchy must have 998 elements.');
end

if numel(system_idx) ~= 998
    error('Networks7_idx_Scheafer1000 must have 998 elements.');
end

if ~isequal(size(colors7), [7, 3])
    error('colors7 must be a 7 x 3 matrix.');
end

valid_idx = isfinite(x) & isfinite(y) & isfinite(system_idx);

x_valid = x(valid_idx);
y_valid = y(valid_idx);
system_valid = system_idx(valid_idx);

[r, p] = corr(x_valid, y_valid, ...
    'Type', 'Pearson', ...
    'Rows', 'complete');

fprintf('Pearson correlation between pattern_2 and the functional gradient:\n');
fprintf('r = %.4f\n', r);
fprintf('p = %.4g\n', p);
fprintf('N = %d\n', numel(x_valid));

%% Plot pattern 2 versus the functional gradient

% Unified figure parameters
panel_w   = 3.0;    % inch
panel_h   = 2.4;    % inch

axis_fs   = 10;
label_fs  = 12;
annot_fs  = 12;

axis_w    = 1.2;
scatter_sz = 14;

out_name = 'Canonical_shortest-path_propagation_pattern_2';

% Create figure
fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, panel_w, panel_h]);

ax = axes(fig);
hold(ax, 'on');

set(ax, ...
    'FontSize', axis_fs, ...
    'LineWidth', axis_w, ...
    'TickDir', 'out', ...
    'TickLength', [0.015 0.015], ...
    'Box', 'off', ...
    'Layer', 'top');

xlim([1.2 3.2]);
ylim([-4.0 6.0]);

% Scatter plot by functional system
for sys = 1:7

    idx = system_valid == sys;

    scatter(ax, x_valid(idx), y_valid(idx), ...
        scatter_sz, ...
        repmat(colors7(sys, :), sum(idx), 1), ...
        'filled', ...
        'MarkerFaceAlpha', 0.75, ...
        'MarkerEdgeAlpha', 0.75);
end

% Linear fitting line
coef = polyfit(x_valid, y_valid, 1);
x_fit = linspace(min(x_valid), max(x_valid), 200);
y_fit = polyval(coef, x_fit);

plot(ax, x_fit, y_fit, ...
    '-', ...
    'Color', 'k', ...
    'LineWidth', 2.0);

% Annotation
txt = sprintf('$r = %.3f$\n$p < 0.001$', r);

x_pos = min(x_valid) + 0.65 * range(x_valid);
y_pos = max(y_valid) - 0.10 * range(y_valid);

text(ax, x_pos, y_pos, txt, ...
    'FontSize', annot_fs, ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'Interpreter', 'latex');

% Axis labels
xlabel(ax, 'Mean propagation steps', ...
    'FontSize', label_fs);

ylabel(ax, 'Functional gradient', ...
    'FontSize', label_fs);

% Export figure
exportgraphics(fig, [out_name '.tif'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

exportgraphics(fig, [out_name '.png'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

%% Relationship between propagation pattern 1 and the functional gradient

x = double(pattern_1(:));
y = double(functional_connect_hierarchy(:));
system_idx = Networks7_idx_Scheafer1000(:);

if numel(x) ~= 998
    error('pattern_1 must have 998 elements.');
end

if numel(y) ~= 998
    error('functional_connect_hierarchy must have 998 elements.');
end

if numel(system_idx) ~= 998
    error('Networks7_idx_Scheafer1000 must have 998 elements.');
end

if ~isequal(size(colors7), [7, 3])
    error('colors7 must be a 7 x 3 matrix.');
end

valid_idx = isfinite(x) & isfinite(y) & isfinite(system_idx);

x_valid = x(valid_idx);
y_valid = y(valid_idx);
system_valid = system_idx(valid_idx);

[r, p] = corr(x_valid, y_valid, ...
    'Type', 'Pearson', ...
    'Rows', 'complete');

fprintf('Pearson correlation between pattern_1 and the functional gradient:\n');
fprintf('r = %.4f\n', r);
fprintf('p = %.4g\n', p);
fprintf('N = %d\n', numel(x_valid));

%% Plot pattern 1 versus the functional gradient

% Unified figure parameters
panel_w   = 3.0;    % inch
panel_h   = 2.4;    % inch
axis_fs   = 10;
label_fs  = 12;
annot_fs  = 12;
axis_w    = 1.2;
scatter_sz = 14;
out_name = 'Canonical_shortest-path_propagation_pattern_1';

% Create figure
fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, panel_w, panel_h]);

ax = axes(fig);
hold(ax, 'on');

set(ax, ...
    'FontSize', axis_fs, ...
    'LineWidth', axis_w, ...
    'TickDir', 'out', ...
    'TickLength', [0.015 0.015], ...
    'Box', 'off', ...
    'Layer', 'top');

xlim([1.0 3.2]);
ylim([-4.0 6.0]);

% Scatter plot by functional system
for sys = 1:7

    idx = system_valid == sys;

    scatter(ax, x_valid(idx), y_valid(idx), ...
        scatter_sz, ...
        repmat(colors7(sys, :), sum(idx), 1), ...
        'filled', ...
        'MarkerFaceAlpha', 0.75, ...
        'MarkerEdgeAlpha', 0.75);
end

% Annotation
txt = sprintf('$r = %.3f$\n$p < 0.001$', r);
x_pos = min(x_valid) - 0.05 * range(x_valid);
y_pos = max(y_valid) - 0.05 * range(y_valid);

% Linear fitting line
coef = polyfit(x_valid, y_valid, 1);
x_fit = linspace(min(x_valid), max(x_valid), 200);
y_fit = polyval(coef, x_fit);

plot(ax, x_fit, y_fit, ...
    '-', ...
    'Color', 'k', ...
    'LineWidth', 2.0);

text(ax, x_pos, y_pos, txt, ...
    'FontSize', annot_fs, ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'Interpreter', 'latex');

% Axis labels
xlabel(ax, 'Mean propagation steps', ...
    'FontSize', label_fs);

ylabel(ax, 'Functional gradient', ...
    'FontSize', label_fs);

% Export figure
%
% exportgraphics(fig, [out_name '.tif'], ...
%     'Resolution', 600, ...
%     'BackgroundColor', 'white');
%
% exportgraphics(fig, [out_name '.png'], ...
%     'Resolution', 600, ...
%     'BackgroundColor', 'white');
