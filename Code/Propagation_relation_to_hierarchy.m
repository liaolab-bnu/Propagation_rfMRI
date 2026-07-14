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

%% Propagation shortest paths along the principal functional gradient
% This script tests whether directed propagation shortest paths follow the
% principal functional gradient.
%
% Required input variable:
%   - FIG2A_Propagation_probability_matrix : 998 x 998 propagation probability matrix
%
% Required function:
%   - compute_principal_functional_gradient.m
%
% Main output variables:
%   - shortest_paths : 998 x 998 directed shortest-path matrix
%   - hierarchy_index : 998 x 1 principal functional gradient
%   - r_all : 998 x 1 Spearman correlations
%   - r_all_null : 998 x n_perm null distribution
%
% Notes:
%   The principal functional gradient is computed in a separate function.
%   Intermediate group-level FC matrices are not retained in the main
%   workspace.

clc

%% Configuration

data_dir = 'path';
load('path\FIG2A_Propagation_probability_matrix');
figure_data_dir = fullfile(data_dir, 'path');

sublist_file = fullfile(figure_data_dir, 'Sublistdata.mat');
keep_file    = fullfile(figure_data_dir, 'keep_subjID_data.mat');

remove_idx = [555, 908];

binary_threshold = 0.0491;
n_perm = 1000;

out_name = 'Propagation_relation_to_hierarchical';

%% Threshold-dependent weak and strong connectedness analysis

A_thresh = FIG2A_Propagation_probability_matrix;

n_nodes = size(A_thresh, 1);

% Threshold range
thresholds = linspace(0, 0.60, 160);
n_thresh = length(thresholds);

% Initialize connectedness results
n_weak_components = zeros(n_thresh, 1);
n_strong_components = zeros(n_thresh, 1);

for t = 1:n_thresh

    thresh = thresholds(t);

    % Apply threshold: connections below the threshold are set to zero
    adj_thresh = A_thresh;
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
set(gca, 'FontSize', 26);
plot(thresholds, n_weak_components, '-o', ...
    'LineWidth', 2.5, ...
    'DisplayName', 'Weakly connected');
hold on;
plot(thresholds, n_strong_components, '-s', ...
    'LineWidth', 2.5, ...
    'DisplayName', 'Strongly connected');
xlabel('Global threshold', 'FontSize', 26);
ylabel('Number of connected components', 'FontSize', 26);
legend('Location', 'northeast');
set(gca, 'FontSize', 26);
title('Weak and strong connectivity across thresholds', 'FontSize', 28);

%% Binarize the propagation network
A_binary = A_thresh;
A_binary(A_binary < binary_threshold) = 0;
A_binary(A_binary >= binary_threshold) = 1.0;

% Compute directed shortest paths
G = digraph(A_binary);
% Initialize the shortest-path matrix
shortest_paths = inf(n_nodes, n_nodes);
% Compute shortest paths from each source node to all target nodes
for i = 1:n_nodes
    shortest_paths(i, :) = distances(G, i);
end
% Replace unreachable paths with NaN for downstream analysis
shortest_paths(isinf(shortest_paths)) = NaN;

% Compute the principal functional gradient
hierarchy_index = compute_principal_functional_gradient( ...
    data_dir, sublist_file, keep_file, remove_idx);

% Correlate shortest paths with the principal functional gradient
r_all = zeros(n_nodes, 1);

for i = 1:n_nodes
    x = shortest_paths(i, :)';
    r_all(i) = corr(x, hierarchy_index, 'Type', 'Spearman');
end

%% Null model
r_all_null = zeros(n_nodes, n_perm);

% The null model shuffles the target-node order within each source-node
% shortest-path profile while preserving the diagonal element.
for perm = 1:n_perm
    shuffled_sp = zeros(size(shortest_paths));
    for i = 1:n_nodes
        row_i = shortest_paths(i, :);
        diag_val = row_i(i);
        other_cols = [1:i-1, i+1:n_nodes];
        permuted_cols = other_cols(randperm(length(other_cols)));
        shuffled_sp(i, i) = diag_val;
        shuffled_sp(i, other_cols) = row_i(permuted_cols);
    end

    for i = 1:n_nodes
        x = shuffled_sp(i, :)';
        r_all_null(i, perm) = corr(x, hierarchy_index, 'Type', 'Spearman');
    end
end

%% Visualize the distribution of hierarchy-related correlations

% Unified figure parameters
panel_w   = 3.0;    % inch
panel_h   = 2.4;    % inch
axis_fs   = 10;     % Main-axis tick font size
label_fs  = 12;     % Main-axis label font size
inset_axis_fs  = 8;     % Inset-axis tick font size
inset_title_fs = 12;    % Inset title font size
axis_w = 1.2;       % Axis line width

% Histogram bins
binEdges = linspace(-1, 1, 31);
binCenters = (binEdges(1:end-1) + binEdges(2:end)) / 2;
[count_real, ~] = histcounts(r_all, binEdges);
[count_null, ~] = histcounts(r_all_null(:), binEdges);

% Create figure
fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, panel_w, panel_h]);

% Main histogram
ax1 = axes('Parent', fig);
hold(ax1, 'on');
bar(ax1, binCenters, count_real / sum(count_real), ...
    'FaceColor', [27, 209, 165]/255, ...
    'EdgeColor', 'none');

set(ax1, 'FontSize', axis_fs, ...
         'LineWidth', axis_w, ...
         'TickDir', 'out', ...
         'TickLength', [0.015 0.015], ...
         'Box', 'off', ...
         'Layer', 'top', ...
         'XAxisLocation', 'bottom', ...
         'YAxisLocation', 'left');

xlabel(ax1, 'Correlation', 'FontSize', label_fs);
ylabel(ax1, 'Frequency', 'FontSize', label_fs);

% Inset histogram for the null model
ax2 = axes('Parent', fig, 'Position', [0.42, 0.54, 0.25, 0.30]);
set(ax2, 'FontSize', inset_axis_fs, ...
         'LineWidth', 1.0, ...
         'TickDir', 'out', ...
         'TickLength', [0.015 0.015], ...
         'Box', 'on', ...
         'Layer', 'top');

bar(ax2, binCenters, count_null / sum(count_null), ...
    'FaceColor', [128, 118, 163]/255, ...
    'EdgeColor', 'none', ...
    'FaceAlpha', 0.9);

title(ax2, 'Null model', ...
    'FontSize', inset_title_fs, ...
    'FontWeight', 'normal');

% Make sure the main axis remains box-free
box(ax1, 'off');
set(ax1, 'Box', 'off', ...
         'XAxisLocation', 'bottom', ...
         'YAxisLocation', 'left');

%% Export figure files

exportgraphics(fig, [out_name '.pdf'], ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');

exportgraphics(fig, [out_name '.tif'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');
