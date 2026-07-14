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

%% Spin-based spatial permutation test
% This script assesses the spatial association between canonical
% propagation pattern 2 and the principal functional gradient using a
% hemisphere-preserving spin-based spatial permutation test.
%
% Main analysis steps:
%   1. Load canonical propagation pattern 2 and the principal functional
%      gradient.
%   2. Load parcel-wise spherical coordinates and hemisphere labels.
%   3. Calculate the observed Spearman spatial correlation.
%   4. Generate hemisphere-preserving spherical rotations.
%   5. Reassign rotated parcels using one-to-one Hungarian matching.
%   6. Construct a spatial null distribution from 10,000 spin permutations.
%   7. Calculate the spatial-autocorrelation-corrected p_spin value.
%   8. Save the spin-test results and null-distribution figure.
%
% Required input files:
%   - SI_FIG9MSC_data_for_spintest_20260708.mat
%   - Schaefer1000_fsaverage_sphere_centroids_7Networks.mat
%
% Required functions:
%   - make_spin_indices_parcel.m
%   - random_rotation_matrix.m
%   - assign_rotated_points.m
%
% Required toolbox:
%   - Optimization Toolbox, when Hungarian matching is used
%
% Main output variables:
%   - r_obs                  : observed Spearman spatial correlation
%   - p_naive                : uncorrected parametric p-value
%   - r_null                 : spin-based spatial null distribution
%   - p_spin_two_tailed      : two-tailed spin-corrected p-value
%   - p_spin_one_tailed      : one-tailed spin-corrected p-value
%   - spin_idx               : parcel reassignment indices
%
% Notes:
%   The analysis uses 998 cortical parcels after excluding two parcels from
%   the Schaefer-1000 parcellation. The random seed is fixed to ensure
%   reproducibility.

%% ============================================================
% Figure 4: Spin test for the spatial correlation between canonical
% propagation pattern 2 and the principal functional gradient.
%
% The script calculates the observed Spearman correlation, constructs a
% spatial null distribution using hemisphere-preserving spherical
% rotations, calculates spin-corrected p-values, and saves the results.
%% ============================================================

clc;
clear
close all

%% Project-relative paths
% Expected repository structure:
%   Codes/04_PropagationPatterns/  - this script
%   Codes/Utilities/               - spin-test utility functions
%   Data/Figure4/                  - input data and generated outputs

SCRIPT_DIR = fileparts(mfilename('fullpath'));
PROJECT_DIR = fileparts(fileparts(SCRIPT_DIR));

SPIN_DIR = fullfile(PROJECT_DIR, 'Data', 'Figure4');
UTILITIES_DIR = fullfile(PROJECT_DIR, 'Codes', 'Utilities');

if ~exist(SPIN_DIR, 'dir')
    error('Figure 4 data directory not found: %s', SPIN_DIR);
end

if ~exist(UTILITIES_DIR, 'dir')
    error('Utilities directory not found: %s', UTILITIES_DIR);
end

addpath(UTILITIES_DIR);

input_file = fullfile(SPIN_DIR, ...
    'Data_for_spintest.mat');

sphere_centroid_file = fullfile(SPIN_DIR, ...
    'Schaefer1000_fsaverage_sphere_centroids_7Networks.mat');

if ~exist(input_file, 'file')
    error('Spin-test input file not found: %s', input_file);
end

if ~exist(sphere_centroid_file, 'file')
    error('Spherical-centroid file not found: %s', sphere_centroid_file);
end

load(input_file);

%% =========================
% 1. Load spherical-centroid information
% =========================

load(sphere_centroid_file, ...
    'sphere_xyz_Schaefer998', ...
    'hemi_Schaefer998', ...
    'keep_idx998', ...
    'removed_roi');

fprintf('Loaded spherical coordinates:\n');
fprintf('sphere_xyz_Schaefer998: %d x %d\n', size(sphere_xyz_Schaefer998,1), size(sphere_xyz_Schaefer998,2));
fprintf('hemi_Schaefer998: %d x %d\n', size(hemi_Schaefer998,1), size(hemi_Schaefer998,2));
fprintf('Removed ROI: %d, %d\n\n', removed_roi(1), removed_roi(2));

%% =========================
% 2. Prepare the propagation pattern and functional gradient
% =========================
% x: propagation pattern
% y: principal functional connectivity gradient

x_raw = double(pattern_2(:));
y_raw = double(functional_connect_hierarchy(:));

% If an input contains 1000 parcels, automatically remove parcels 555 and 908
if numel(x_raw) == 1000
    x = x_raw(keep_idx998);
elseif numel(x_raw) == 998
    x = x_raw;
else
    error('pattern_2 must be either 998 x 1 or 1000 x 1.');
end

if numel(y_raw) == 1000
    y = y_raw(keep_idx998);
elseif numel(y_raw) == 998
    y = y_raw;
else
    error('functional_connect_hierarchy must be either 998 x 1 or 1000 x 1.');
end

sphere_xyz = double(sphere_xyz_Schaefer998);
hemi = double(hemi_Schaefer998(:));

% Basic input checks
assert(numel(x) == 998, 'x must have 998 elements.');
assert(numel(y) == 998, 'y must have 998 elements.');
assert(all(size(sphere_xyz) == [998 3]), 'sphere_xyz must be 998 x 3.');
assert(numel(hemi) == 998, 'hemi must have 998 elements.');

% Check whether spherical coordinates are unit vectors
norm_xyz = vecnorm(sphere_xyz, 2, 2);
fprintf('Sphere coordinate norm range: %.12f - %.12f\n', ...
    min(norm_xyz), max(norm_xyz));

if max(abs(norm_xyz - 1)) > 1e-6
    warning('Some sphere coordinates are not unit vectors. They will be normalized.');
    sphere_xyz = sphere_xyz ./ vecnorm(sphere_xyz, 2, 2);
end

%% =========================
% 3. Identify valid parcels
% =========================
% Under the expected input configuration, all 998 parcels should be valid.
% Parcels containing NaN or Inf values are excluded.
% The main analysis is expected to retain all 998 parcels.

valid_idx = isfinite(x) & isfinite(y) & ...
            all(isfinite(sphere_xyz), 2) & ...
            isfinite(hemi);

fprintf('Valid ROIs: %d / 998\n', sum(valid_idx));

if sum(valid_idx) ~= 998
    warning(['Not all 998 ROIs are valid. Spin test will be performed on valid ROIs only. ' ...
             'Please check whether this is expected.']);
end

x_valid = x(valid_idx);
y_valid = y(valid_idx);
sphere_xyz_valid = sphere_xyz(valid_idx, :);
hemi_valid = hemi(valid_idx);

sphere_xyz_valid = sphere_xyz_valid ./ vecnorm(sphere_xyz_valid, 2, 2);


% =========================
% 4. Calculate the observed Spearman correlation
% =========================

[r_obs, p_naive] = corr(x_valid, y_valid, ...
    'Type', 'Spearman', ...
    'Rows', 'complete');

fprintf('\nObserved spatial correlation:\n');
fprintf('r_obs   = %.6f\n', r_obs);
fprintf('p_naive = %.6g  (not spatially corrected)\n', p_naive);
fprintf('N       = %d\n', numel(x_valid));

%% =========================
% 5. Generate or load spin permutation indices
% =========================

n_perm = 10000;
rng_seed = 26710943;

% nearest: faster, but duplicate parcel assignments are allowed
% hungarian: one-to-one matching; slower and requires Optimization Toolbox
method = 'hungarian';

spin_idx_file = fullfile(SPIN_DIR, ...
    sprintf('spin_idx_Schaefer998_%dperm_%s_seed%d.mat', ...
    n_perm, method, rng_seed));

if exist(spin_idx_file, 'file')
    fprintf('\nLoading existing spin index:\n%s\n', spin_idx_file);
    load(spin_idx_file, 'spin_idx', 'n_perm', 'method', 'rng_seed');
else
    fprintf('\nGenerating spin index...\n');
    fprintf('n_perm = %d\n', n_perm);
    fprintf('method = %s\n', method);
    fprintf('rng_seed = %d\n', rng_seed);

    spin_idx = make_spin_indices_parcel( ...
        sphere_xyz_valid, ...
        hemi_valid, ...
        n_perm, ...
        method, ...
        rng_seed);

    save(spin_idx_file, ...
        'spin_idx', 'n_perm', 'method', 'rng_seed', ...
        'valid_idx', '-v7.3');

    fprintf('Spin index saved:\n%s\n', spin_idx_file);
end

% Check the dimensions of spin_idx
assert(size(spin_idx, 1) == numel(x_valid), 'spin_idx row number mismatch.');
assert(size(spin_idx, 2) == n_perm, 'spin_idx permutation number mismatch.');

%% =========================
% 6. Calculate the spin-based null distribution
% =========================

fprintf('\nComputing spin null distribution...\n');

% Each column contains one rotated version of x
x_spin_all = x_valid(double(spin_idx));   % N x n_perm

% Correlate each spun map with y_valid
r_null = corr(x_spin_all, y_valid, ...
    'Type', 'Spearman', ...
    'Rows', 'pairwise');

r_null = r_null(:);

% Two-tailed spin-corrected p-value
p_spin_two_tailed = ...
    (sum(abs(r_null) >= abs(r_obs)) + 1) / (n_perm + 1);

% Directional one-tailed p-value retained for reference
if r_obs >= 0
    p_spin_one_tailed = ...
        (sum(r_null >= r_obs) + 1) / (n_perm + 1);
else
    p_spin_one_tailed = ...
        (sum(r_null <= r_obs) + 1) / (n_perm + 1);
end

fprintf('\nSpin test result:\n');
fprintf('r_obs              = %.6f\n', r_obs);
fprintf('p_naive            = %.6g\n', p_naive);
fprintf('p_spin_two_tailed  = %.6g\n', p_spin_two_tailed);
fprintf('p_spin_one_tailed  = %.6g\n', p_spin_one_tailed);
fprintf('n_perm             = %d\n', n_perm);

%% =========================
% 7. Save spin-test results
% =========================
out_result = fullfile(SPIN_DIR, ...
    'FIG4_Pattern2_vs_functional_gradient_spin_test_result.mat');

save(out_result, ...
    'r_obs', ...
    'p_naive', ...
    'p_spin_two_tailed', ...
    'p_spin_one_tailed', ...
    'r_null', ...
    'n_perm', ...
    'method', ...
    'rng_seed', ...
    'valid_idx', ...
    'spin_idx_file', ...
    '-v7.3');
fprintf('\nSaved spin test result:\n%s\n', out_result);
%% =========================
% 8. Plot the spin-based null distribution
% =========================
fig = figure('Color', 'w');
set(fig, 'Units', 'inches');
set(fig, 'Position', [1, 1, 3.2, 2.5]);
ax = axes(fig);
hold(ax, 'on');
histogram(ax, r_null, ...
    40, ...
    'Normalization', 'probability', ...
    'FaceColor', [0.75 0.75 0.75], ...
    'EdgeColor', 'none');
xline(ax, r_obs, ...
    'r-', ...
    'LineWidth', 2.0);

set(ax, ...
    'FontSize', 10, ...
    'LineWidth', 1.2, ...
    'TickDir', 'out', ...
    'TickLength', [0.015 0.015], ...
    'Box', 'off', ...
    'Layer', 'top');
xlabel(ax, 'Null correlation');
ylabel(ax, 'Relative frequency');

if p_spin_two_tailed < 0.001
    title_txt = sprintf('r = %.3f, p_{spin} < 0.001', r_obs);
else
    title_txt = sprintf('r = %.3f, p_{spin} = %.3f', ...
        r_obs, p_spin_two_tailed);
end
title(ax, title_txt, ...
    'FontSize', 11, ...
    'FontWeight', 'normal');

out_fig = fullfile(SPIN_DIR, ...
    'FIG4_Pattern2_vs_gradient_spin_null_distribution');

exportgraphics(fig, [out_fig '.png'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

exportgraphics(fig, [out_fig '.tif'], ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

fprintf('Saved null distribution figure:\n%s.png\n', out_fig);

% =========================
% 9. Generate the annotation text used in Figure 4
% =========================

if p_spin_two_tailed < 0.001
    fig4_txt = sprintf('$r = %.3f$\\n$p_{spin} < 0.001$', r_obs);
else
    fig4_txt = sprintf('$r = %.3f$\\n$p_{spin} = %.3f$', ...
        r_obs, p_spin_two_tailed);
end

fprintf('\nSuggested annotation for Figure 4:\n%s\n', fig4_txt);