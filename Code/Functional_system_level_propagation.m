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

%% System-level modularity analysis for propagation probability
% This script computes the functional-system-level propagation matrix,
% applies a global threshold to retain stronger directed edges, visualizes
% the resulting directed network, and performs directed weighted modularity
% detection using the Brain Connectivity Toolbox.
%
% Required input variables:
%   - FIG2A_Propagation_probability_matrix : 998 x 998 propagation probability matrix
%
% Required external script:
%   - Schaefer1000_7_functional_system_read.m
%
% Variables expected from Scheafer1000_7_read.m:
%   - Networks7_idx_Schaefer1000 : 998 x 1 functional system labels, values 1 to 7
%   - unique_systems_name        : 7 x 1 cell array of functional system names
%   - colors7                    : 7 x 3 RGB color matrix for seven functional systems
%
% Required toolbox:
%   - Brain Connectivity Toolbox, for modularity_dir

%% Read Schaefer-1000 7-network system labels

% The following script should be run before system-level analysis.
% It provides network labels and colors for the Schaefer-1000 parcellation.
run('path\Schaefer1000_7_functional_system_read.m')

%% Sort nodes according to the Kong / Thomas Yeo 7 functional systems

clc
load('path\FIG2A_Propagation_probability_matrix.mat');
matrix_998_REST1 = FIG2A_Propagation_probability_matrix;

% Assumed variables:
%   matrix_998_REST1            : 998 x 998 asymmetric propagation probability matrix
%   Networks7_idx_Schaefer1000  : 998 x 1 functional system labels, values 1 to 7
%   unique_systems_name         : 7 x 1 cell array of functional system names

% Step 1: sort nodes by system label from 1 to 7
sorted_indices = [];
for system = 1:7
    system_indices = find(Networks7_idx_Schaefer1000 == system);
    sorted_indices = [sorted_indices; system_indices];
end

% Confirm that all nodes are included
assert(numel(sorted_indices) == 998, 'Node number does not match 998.');

% Step 2: reorder the propagation matrix
sorted_matrix = matrix_998_REST1(sorted_indices, sorted_indices);

% Step 3: identify system boundaries after sorting
sorted_systems = Networks7_idx_Schaefer1000(sorted_indices);
boundaries = find(diff(sorted_systems));
boundaries = [boundaries; length(sorted_systems)];

%% Compute the 7 x 7 system-level propagation probability matrix
% Rows indicate source systems, and columns indicate target systems.

clc

% Assumed variables:
%   sorted_matrix       : 998 x 998 sorted asymmetric propagation probability matrix
%   sorted_systems      : 998 x 1 system labels after sorting
%   unique_systems_name : 7 x 1 cell array of functional system names

n_systems = 7;
avg_matrix = zeros(n_systems, n_systems);

for i = 1:n_systems
    for j = 1:n_systems

        % Row indices correspond to source systems
        row_idx = find(sorted_systems == i);

        % Column indices correspond to target systems
        col_idx = find(sorted_systems == j);

        % Extract the system-to-system submatrix
        sub_matrix = sorted_matrix(row_idx, col_idx);

        % For within-system propagation, exclude node-to-self diagonal entries
        if i == j
            n_tmp = size(sub_matrix, 1);
            sub_matrix(1:n_tmp+1:end) = NaN;
        end

        % Compute the mean while ignoring NaN entries
        avg_matrix(i, j) = mean(sub_matrix(:), 'omitnan');
    end
end

%% Visualize the 7 x 7 system-level propagation probability matrix

figure('Position', [100, 100, 1000, 1000]);
imagesc(avg_matrix);
set(gca, 'FontSize', 24);
colormap('sky');
colorbar;
title('Propagation probability between functional systems', 'FontSize', 24);
xlabel('Target');
ylabel('Source');
axis square;

% Set axis tick labels
set(gca, 'XTick', 1:7, 'XTickLabel', unique_systems_name, ...
         'YTick', 1:7, 'YTickLabel', unique_systems_name, ...
         'TickLabelInterpreter', 'none', ...
         'FontSize', 24, 'XTickLabelRotation', 45);

% Add numeric labels to each cell
for i = 1:n_systems
    for j = 1:n_systems
        value = avg_matrix(i, j);
        text(j, i, sprintf('%.3f', value), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 18, ...
            'Color', 'k', ...
            'FontWeight', 'bold');
    end
end

%% Remove within-system diagonal values for graph-level analysis
groupMean_new = avg_matrix;
% Set diagonal elements to zero
for i = 1:7
    groupMean_new(i, i) = 0;
end

%% Threshold-dependent weak and strong connectedness analysis
% groupMean_new is a 7 x 7 asymmetric probability matrix representing
% directed propagation between functional systems.
n_systems = 7;
% Maximum off-diagonal value
max_val = max(groupMean_new(~eye(n_systems)));

% Threshold range from 0 to the maximum off-diagonal value
thresholds = linspace(0, max_val, 80);
n_thresh = length(thresholds);

% Initialize connectedness results
n_weak_components = zeros(n_thresh, 1);
n_strong_components = zeros(n_thresh, 1);

for t = 1:n_thresh
    thresh = thresholds(t);
    % Apply threshold: connections below the threshold are set to zero
    adj_thresh = groupMean_new;
    adj_thresh(adj_thresh < thresh) = 0;

    % Construct a directed graph
    G = digraph(adj_thresh);

    % Weak connectedness:
    % Convert the directed graph to an undirected graph
    UG = graph(adj_thresh + adj_thresh');
    n_weak_components(t) = max(conncomp(UG));

    % Strong connectedness:
    % Compute the number of strongly connected components
    n_strong_components(t) = max(conncomp(G, 'Type', 'strong'));
end

%% Visualize threshold-dependent connectedness
figure('Position', [100, 100, 1200, 900]);
plot(thresholds, n_weak_components, '-o', ...
    'LineWidth', 2.5, ...
    'DisplayName', 'Weakly Connected');
hold on;
plot(thresholds, n_strong_components, '-s', ...
    'LineWidth', 2.5, ...
    'DisplayName', 'Strongly Connected');

xlabel('Global Threshold');
ylabel('Number of Connected Components');
legend('Location', 'northeast');
title('Weak vs. Strong Connectivity across Thresholds');
set(gca, 'FontSize', 24);

%% Retain stronger directed edges at the functional-system level
clc
groupMean_new_Global_threshold = groupMean_new;
groupMean_new_Global_threshold(groupMean_new_Global_threshold < 0.03788) = 0; 
% the global threshold was based on the number of connected components

%% Create a directed graph for system-level network visualization
clc
% Visualization parameters
min_width = 0.5;           % Minimum edge width
max_width = 8.0;           % Maximum edge width
show_edge_labels = true;   % Whether to show edge values
remove_zero_edges = true;  % Whether to remove zero-weight edges
% Create a directed graph object
G = digraph(groupMean_new_Global_threshold, unique_systems_name);

%% Visualize the functional-system-level propagation network
% Fig2F: Propagation network between functional systems

clc

% Unified figure parameters
panel_w   = 3.0;    % inch
panel_h   = 2.4;    % inch
axis_fs   = 10;     % Axis font size
legend_fs = 10;     % Legend font size
edge_fs   = 9;      % Edge label font size
node_fs   = 9;      % Node label font size
out_name = 'Functional_system_level_propagation_skeleton';
% Create figure
fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, panel_w, panel_h]);
% Plot directed graph
layout_style = 'force';
h = plot(G, ...
    'Layout', layout_style, ...
    'NodeLabel', {}, ...
    'ArrowSize', 6);
% Node settings
h.MarkerSize = 8;
h.NodeColor = colors7;
% Edge width settings
edge_weights = G.Edges.Weight;
valid_weights = edge_weights(~isnan(edge_weights));
edge_weights_normalized = (edge_weights - min(valid_weights)) / ...
    (max(valid_weights) - min(valid_weights));
edge_weights_normalized = edge_weights_normalized.^(0.33);
edge_widths = min_width + edge_weights_normalized * (max_width - min_width);
h.LineWidth = edge_widths / 3;

% Edge color settings
cool_edge = [0.62 0.72 0.82];
h.EdgeColor = cool_edge;

try
    h.EdgeAlpha = 0.85;
catch
end

% Optional panel title
% annotation(fig, 'textbox', [0 0.93 1 0.06], ...
%     'String', 'Modular organization', ...
%     'LineStyle', 'none', ...
%     'HorizontalAlignment', 'center', ...
%     'VerticalAlignment', 'middle', ...
%     'FontSize', title_fs, ...
%     'FontWeight', 'normal');

axis off;
set(gca, 'FontSize', axis_fs);

h.EdgeFontSize = edge_fs;
h.NodeFontSize = node_fs;

% Legend
hold on;
leg_handles = gobjects(length(unique_systems_name), 1);

for i = 1:length(unique_systems_name)
    leg_handles(i) = scatter(nan, nan, h.MarkerSize^2, colors7(i, :), ...
        'filled', ...
        'DisplayName', unique_systems_name{i});
end

lgd = legend(leg_handles, unique_systems_name, ...
    'Location', 'eastoutside', ...
    'FontSize', legend_fs, ...
    'Box', 'off');

try
    lgd.ItemTokenSize = [10 10];
catch
end

hold off;

%% Export figure files

% Vector PDF
exportgraphics(fig, [out_name '.pdf'], ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');

% High-resolution TIFF
exportgraphics(fig, [out_name '.tif'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

% MATLAB FIG file for later editing
savefig(fig, [out_name '.fig']);

%% Directed weighted modularity detection

W = double(groupMean_new_Global_threshold);

% Check matrix size
if ~isequal(size(W), [7 7])
    error('groupMean_new_Global_threshold must be a 7 x 7 matrix.');
end

% Replace NaN and Inf values with zeros
W(~isfinite(W)) = 0;

% Remove self-connections
W(1:size(W, 1)+1:end) = 0;

% Check whether the matrix contains negative weights
if any(W(:) < 0)
    error('modularity_dir requires a nonnegative directed weighted matrix.');
end

%% Check whether the BCT function is available

if exist('modularity_dir', 'file') ~= 2
    error('BCT function modularity_dir was not found. Please add Brain Connectivity Toolbox to the MATLAB path.');
end

%% Run directed weighted modularity detection

gamma = 1;   % Default resolution parameter

[Ci, Q] = modularity_dir(W, gamma);

% Ci: 7 x 1 module assignment for each functional system
% Q : modularity quality

%% Print modularity results

fprintf('\nDirected weighted modularity detection\n');
fprintf('Gamma = %.2f\n', gamma);
fprintf('Modularity Q = %.6f\n\n', Q);

% Use functional system names if available; otherwise use System 1 to System 7
if exist('unique_systems_name', 'var') && numel(unique_systems_name) == 7
    system_names = unique_systems_name(:);
else
    system_names = arrayfun(@(x) sprintf('System %d', x), 1:7, ...
        'UniformOutput', false)';
end

ResultTable = table;
ResultTable.System = system_names;
ResultTable.Module = Ci(:);

disp(ResultTable);

%% Sort systems by module assignment for visual inspection

[Ci_sorted, sort_idx] = sort(Ci);
W_sorted = W(sort_idx, sort_idx);
system_names_sorted = system_names(sort_idx);

fprintf('\nModule-sorted system order:\n');
disp(table(system_names_sorted, Ci_sorted, ...
    'VariableNames', {'System', 'Module'}));
