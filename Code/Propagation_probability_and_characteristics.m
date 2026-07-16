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

clear; 
clc; 
close all

%% Load propagation probability matrix
load('path\FIG2A_Propagation_probability_matrix.mat');

%% Fig2A: Propagation probability matrix

% =========================
% Unified visualization parameters
% =========================
panel_w   = 3.0;    % inch
panel_h   = 2.4;    % inch
axis_fs     = 10;   % Axis tick font size
label_fs    = 12;   % xlabel / ylabel font size
axis_w    = 1.2;    % Axis line width

out_name = 'Fig2A_propagation_probability_matrix';

% =========================
% Custom colormap
% =========================
c1 = [10 144 216] / 255;
c2 = [255 254 248] / 255;
c3 = [255 64 0] / 255;

n  = 100;
n1 = round(n/2);
n2 = n - n1;

r = [linspace(c1(1), c2(1), n1), linspace(c2(1), c3(1), n2)];
g = [linspace(c1(2), c2(2), n1), linspace(c2(2), c3(2), n2)];
b = [linspace(c1(3), c2(3), n1), linspace(c2(3), c3(3), n2)];

cmap = [r(:) g(:) b(:)];

% =========================
% Create figure
% =========================
fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, panel_w, panel_h]);

ax = axes(fig);

set(ax, 'FontSize', axis_fs, ...
        'LineWidth', axis_w, ...
        'TickDir', 'out', ...
        'TickLength', [0.015 0.015], ...
        'Box', 'off', ...
        'Layer', 'top');

% =========================
% Plotting matrix: set diagonal elements to white only for visualization
% =========================
A_plot = FIG2A_Propagation_probability_matrix;
nNode = size(A_plot, 1);
A_plot(1:nNode+1:end) = NaN;   % Do not display diagonal elements

% =========================
% Plot matrix
% =========================
ax.Color = [1 1 1];   % Set background to pure white
hImg = imagesc(ax, A_plot);
set(hImg, 'AlphaData', ~isnan(A_plot));   % Make NaN values transparent to show white background

axis(ax, 'image');
axis(ax, 'tight');

% ====== Colormap and colorbar ======
colormap(ax, cmap);
clim(ax, [0 0.35]);

cb = colorbar(ax);
% cb.Label.String = 'Value (0~45%)';
% cb.FontSize = cb_tick_fs;
% cb.Label.FontSize = cb_label_fs;
% cb.Label.FontWeight = 'normal';
% cb.Label.Interpreter = 'none';

% =========================
% Axis labels and title
% =========================
xlabel(ax, 'Target node', 'FontSize', label_fs);
ylabel(ax, 'Seed node', 'FontSize', label_fs);
% title(ax, 'Propagation probability matrix', ...
%     'FontSize', title_fs, ...
%     'FontWeight', 'bold');

% Uncomment the following line if tick labels are not needed
% set(ax, 'XTick', [], 'YTick', []);

% =========================
% Export figures for post-processing
% =========================
% 1) Vector PDF
exportgraphics(fig, [out_name '.pdf'], ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');

% 2) High-resolution TIFF
exportgraphics(fig, [out_name '.tif'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

%% Fig2B: Propagation probability asymmetric matrix
Difference_matrix = FIG2A_Propagation_probability_matrix - FIG2A_Propagation_probability_matrix';
% =========================
% Unified visualization parameters
% =========================
panel_w   = 3.0;    % inch
panel_h   = 2.4;    % inch

axis_fs     = 10;   % Axis tick font size
label_fs    = 12;   % xlabel / ylabel font size
cb_tick_fs  = 10;   % Colorbar tick font size
cb_label_fs = 12;   % Colorbar label font size

axis_w    = 1.2;    % Axis line width

out_name = 'Fig2B_propagation_probability_asymmetric_matrix';

% =========================
% Custom colormap
% =========================
c1 = [10 144 216] / 255;
c2 = [255 254 248] / 255;
c3 = [255 64 0] / 255;

n  = 100;
n1 = round(n/2);
n2 = n - n1;

r = [linspace(c1(1), c2(1), n1), linspace(c2(1), c3(1), n2)];
g = [linspace(c1(2), c2(2), n1), linspace(c2(2), c3(2), n2)];
b = [linspace(c1(3), c2(3), n1), linspace(c2(3), c3(3), n2)];

cmap = [r(:) g(:) b(:)];

% =========================
% Create figure
% =========================
fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, panel_w, panel_h]);

ax = axes(fig);

set(ax, 'FontSize', axis_fs, ...
        'LineWidth', axis_w, ...
        'TickDir', 'out', ...
        'TickLength', [0.015 0.015], ...
        'Box', 'off', ...
        'Layer', 'top');

% =========================
% Plot matrix
% =========================
imagesc(ax, Difference_matrix);
axis(ax, 'image');
axis(ax, 'tight');

% ====== Colormap and colorbar ======
colormap(ax, cmap);
clim(ax, [-0.05 0.05]);

cb = colorbar(ax);
% cb.Label.String = 'Value (-10~10%)';
% cb.FontSize = cb_tick_fs;
% cb.Label.FontSize = cb_label_fs;
% cb.Label.FontWeight = 'normal';
% cb.Label.Interpreter = 'none';

% =========================
% Axis labels and title
% =========================
xlabel(ax, 'Target node', 'FontSize', label_fs);
ylabel(ax, 'Seed node', 'FontSize', label_fs);
% title(ax, 'Propagation asymmetry', ...
%     'FontSize', title_fs, ...
%     'FontWeight', 'bold');

% Uncomment the following line if tick labels are not needed
% set(ax, 'XTick', [], 'YTick', []);

% =========================
% Export figures for post-processing
% =========================
% 1) Vector PDF
exportgraphics(fig, [out_name '.pdf'], ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');

% 2) High-resolution TIFF
exportgraphics(fig, [out_name '.tif'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

%% Select subjects after motion-control-based filtering
clc
load('path\Sublist173.mat');
load('path\keep_subjID_final.mat');
% Sublist173        : 173 x 1, subject order corresponding to the HCP-7T data
% keep_subjID_final : 157 x 1, subject IDs retained after head motion control

% Compute the group-level FC matrix

Sublist173 = Sublist173(:); % SubjectID list
keep_subjID_final = keep_subjID_final(:); % SubjectID list with head motion control

% Locate retained subjects in the original list of 173 subjects
[tf, loc_keep] = ismember(keep_subjID_final, Sublist173);

if ~all(tf)
    warning('The following subject IDs were not found in Sublist173:');
    disp(keep_subjID_final(~tf));
end

loc_keep = loc_keep(tf);   % Valid indices
N_sub = numel(loc_keep);   % Expected to be 157

fprintf('Number of subjects used for group-level FC calculation: %d\n', N_sub);

% =========================================================
% 1. REST1
% =========================================================
load('path\REST1_BOLD_signal_time_course.mat') % BOLD signal time course
MTC_REST1 = MTC;
clear MTC

FC_group_REST1 = zeros(1000, 1000, N_sub);

for k = 1:N_sub
    i_sub = loc_keep(k);          % Position in the original list of 173 subjects
    tc = MTC_REST1{i_sub};        % 900 x 1000
    FC_group_REST1(:, :, k) = corr(tc);   % 1000 x 1000
end

FC_group_mean_REST1 = mean(FC_group_REST1, 3);
clear FC_group_REST1 MTC_REST1

% =========================================================
% 2. REST2
% =========================================================
load('path\REST2_BOLD_signal_time_course.mat')
MTC_REST2 = MTC;
clear MTC

FC_group_REST2 = zeros(1000, 1000, N_sub);

for k = 1:N_sub
    i_sub = loc_keep(k);
    tc = MTC_REST2{i_sub};
    FC_group_REST2(:, :, k) = corr(tc);
end

FC_group_mean_REST2 = mean(FC_group_REST2, 3);
clear FC_group_REST2 MTC_REST2

% =========================================================
% 3. REST3
% =========================================================
load('path\REST3_BOLD_signal_time_course.mat')
MTC_REST3 = MTC;
clear MTC

FC_group_REST3 = zeros(1000, 1000, N_sub);

for k = 1:N_sub
    i_sub = loc_keep(k);
    tc = MTC_REST3{i_sub};
    FC_group_REST3(:, :, k) = corr(tc);
end

FC_group_mean_REST3 = mean(FC_group_REST3, 3);
clear FC_group_REST3 MTC_REST3

% =========================================================
% 4. REST4
% =========================================================
load('path\REST4_BOLD_signal_time_course.mat')
MTC_REST4 = MTC;
clear MTC

FC_group_REST4 = zeros(1000, 1000, N_sub);

for k = 1:N_sub
    i_sub = loc_keep(k);
    tc = MTC_REST4{i_sub};
    FC_group_REST4(:, :, k) = corr(tc);
end

FC_group_mean_REST4 = mean(FC_group_REST4, 3);
clear FC_group_REST4 MTC_REST4

% =========================================================
% 5. Average across four runs
% =========================================================
FC_group_mean_4run = mean(cat(3, ...
    FC_group_mean_REST1, ...
    FC_group_mean_REST2, ...
    FC_group_mean_REST3, ...
    FC_group_mean_REST4), 3);

% Compute the group-level principal functional gradient
clc
FC_group_mean_REST1234 = cat(3, FC_group_mean_REST1, FC_group_mean_REST2, ...
           FC_group_mean_REST3, FC_group_mean_REST4);  % 1000 x 1000 x 4
FC_group_mean_REST1234 = mean(FC_group_mean_REST1234, 3);   % Use nanmean(X, 3) if NaN values are present

FC_group_mean_REST1234(1:1001:end) = 0;

%% Directly plot the correlation between propagation asymmetry and FC to show their difference
%% Correlation between propagation asymmetry and FC
% FIG2A_Propagation_probability_matrix : 998 x 998, asymmetric
% FC_raw or FC_group_mean_REST1234

% =========================
% 1. Prepare data
% =========================
P = double(FIG2A_Propagation_probability_matrix);

% If FC_raw already exists, use it directly;
% otherwise, remove rows and columns 555 and 908 from FC_group_mean_REST1234
if exist('FC_raw', 'var')
    FC = double(FC_raw);
else
    FC = double(FC_group_mean_REST1234);

    remove_idx = [555, 908];
    FC(remove_idx, :) = [];
    FC(:, remove_idx) = [];
end

% Check dimensions
if ~isequal(size(P), [998, 998])
    error('FIG2A_Propagation_probability_matrix must be 998 x 998.');
end

if ~isequal(size(FC), [998, 998])
    error('FC matrix must be 998 x 998.');
end

% =========================
% 2. Construct the propagation asymmetry matrix
% =========================
% AAA(i,j) = P(i,j) - P(j,i)
Asymmetric_propagation_probability_matrix = (P - P');

% =========================
% 3. Extract upper-triangular off-diagonal elements
% =========================
n = size(P, 1);

% Upper triangle excluding the diagonal
upper_mask = triu(true(n), 1);

AAA_vec = Asymmetric_propagation_probability_matrix(upper_mask);
FC_vec  = FC(upper_mask);

% Remove NaN / Inf values
valid_idx = isfinite(AAA_vec) & isfinite(FC_vec);

AAA_vec = AAA_vec(valid_idx);
FC_vec  = FC_vec(valid_idx);

% =========================
% 4. Pearson correlation
% =========================
[r, p] = corr(FC_vec, AAA_vec, ...
    'Type', 'Pearson', ...
    'Rows', 'complete');

fprintf('Correlation between FC and propagation asymmetry:\n');
fprintf('r = %.7f\n', r);
fprintf('p = %.7g\n', p);
fprintf('N_edges = %d\n', numel(FC_vec));

%% =========================
% 5. Unified visualization parameters
% =========================
panel_w   = 3.0;    % inch
panel_h   = 2.4;    % inch

axis_fs   = 10;
label_fs  = 12;
title_fs  = 13;
annot_fs  = 12;

axis_w    = 1.2;

out_name = 'FC_vs_propagation_asymmetry_scatter';

% =========================
% 6. Create figure
% =========================
fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, panel_w, panel_h]);

ax = axes(fig);

set(ax, 'FontSize', axis_fs, ...
        'LineWidth', axis_w, ...
        'TickDir', 'out', ...
        'TickLength', [0.015 0.015], ...
        'Box', 'off', ...
        'Layer', 'top');

hold(ax, 'on');

% =========================
% 7. Draw scatter plot
% =========================
scatter(ax, FC_vec, AAA_vec, ...
    8, ...
    'filled', ...
    'MarkerFaceAlpha', 0.22, ...
    'MarkerEdgeAlpha', 0.22);

% Add a linear regression line
p_fit = polyfit(FC_vec, AAA_vec, 1);   % First-order linear fit
x_fit = linspace(min(FC_vec), max(FC_vec), 100);
y_fit = polyval(p_fit, x_fit);

plot(ax, x_fit, y_fit, ...
    '-', ...
    'Color', 'k', ...
    'LineWidth', 2.0);

% =========================
% 8. Axis labels and title
% =========================
xlabel(ax, 'Functional connectivity', ...
    'FontSize', label_fs);

ylabel(ax, 'Asymmetry', ...
    'FontSize', label_fs);

% title(ax, 'FC vs propagation asymmetry', ...
%     'FontSize', title_fs, ...
%     'FontWeight', 'bold');

axis(ax, 'tight');

txt = sprintf('\\itr\\rm = %.3f\n\\itp\\rm < 0.001', r);

x_pos = min(FC_vec)  + 0.05 * range(FC_vec);
y_pos = max(AAA_vec) - 0.08 * range(AAA_vec);

text(ax, x_pos, y_pos, txt, ...
    'FontSize', annot_fs, ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'Interpreter', 'tex');

% =========================
% 10. Export figures
% =========================

% High-resolution TIFF
exportgraphics(fig, [out_name '.tif'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

% High-resolution PNG
exportgraphics(fig, [out_name '.png'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');
