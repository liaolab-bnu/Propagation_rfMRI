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

function hierarchy_index = Compute_principal_functional_gradient(data_dir, sublist_file, keep_file, remove_idx)
%COMPUTE_PRINCIPAL_FUNCTIONAL_GRADIENT Compute the principal functional gradient.
%
% This function computes the group-level functional connectivity matrix
% across four HCP 7T resting-state runs and extracts the first principal
% component from the positive group-level FC matrix.
%
% Inputs:
%   data_dir     - Directory containing REST1-REST4 MTC files
%   sublist_file - MAT file containing Sublist173
%   keep_file    - MAT file containing keep_subjID_final
%   remove_idx   - Parcel indices removed from the Schaefer-1000 atlas
%
% Output:
%   hierarchy_index - 998 x 1 principal functional gradient
%
% Required input files:
%   - REST1_MTC_20250331.mat
%   - REST2_MTC_20250331.mat
%   - REST3_MTC_20250331.mat
%   - REST4_MTC_20250331.mat
%   - Sublist173.mat
%   - keep_subjID_final.mat
%
% Notes:
%   The function keeps intermediate variables local. The main workspace only
%   receives the final 998-node hierarchy_index.

%% Input defaults

if nargin < 4 || isempty(remove_idx)
    remove_idx = [555, 908];
end

REST_files = { ...
    fullfile(data_dir, 'REST1_MTC_20250331.mat'), ...
    fullfile(data_dir, 'REST2_MTC_20250331.mat'), ...
    fullfile(data_dir, 'REST3_MTC_20250331.mat'), ...
    fullfile(data_dir, 'REST4_MTC_20250331.mat')};

%% Check input files

for rest_id = 1:numel(REST_files)
    if ~exist(REST_files{rest_id}, 'file')
        error('REST file not found: %s', REST_files{rest_id});
    end
end

if ~exist(sublist_file, 'file')
    error('Sublist file not found: %s', sublist_file);
end

if ~exist(keep_file, 'file')
    error('Subject inclusion file not found: %s', keep_file);
end

%% Load subject inclusion information

load(sublist_file, 'Sublist173');
load(keep_file, 'keep_subjID_final');

Sublist173 = Sublist173(:);
keep_subjID_final = keep_subjID_final(:);

[is_found, loc_keep] = ismember(keep_subjID_final, Sublist173);

if ~all(is_found)
    warning('Some subjects in keep_subjID_final were not found in Sublist173.');
    disp(keep_subjID_final(~is_found));
end

loc_keep = loc_keep(is_found);
num_subjects_keep = numel(loc_keep);

fprintf('Number of subjects used for group-level FC: %d\n', num_subjects_keep);

%% Compute the mean group-level FC across four resting-state runs

num_runs = numel(REST_files);
FC_group_sum_all_runs = [];

for rest_id = 1:num_runs

    fprintf('Computing group-level FC for REST%d...\n', rest_id);

    S = load(REST_files{rest_id}, 'MTC');
    MTC = S.MTC;

    if numel(MTC) ~= numel(Sublist173)
        error('Number of subjects in MTC does not match Sublist173 for REST%d.', rest_id);
    end

    % Initialize after reading the first retained subject
    first_tc = MTC{loc_keep(1)};
    num_nodes_original = size(first_tc, 2);

    FC_sum_this_run = zeros(num_nodes_original, num_nodes_original);

    for k = 1:num_subjects_keep

        subj_original_idx = loc_keep(k);
        tc = MTC{subj_original_idx};

        FC_sum_this_run = FC_sum_this_run + corr(tc);
    end

    FC_mean_this_run = FC_sum_this_run / num_subjects_keep;

    if isempty(FC_group_sum_all_runs)
        FC_group_sum_all_runs = zeros(size(FC_mean_this_run));
    end

    FC_group_sum_all_runs = FC_group_sum_all_runs + FC_mean_this_run;

    clear S MTC first_tc FC_sum_this_run FC_mean_this_run tc; % clear
end

FC_group_mean = FC_group_sum_all_runs / num_runs;

%% Prepare the group-level FC matrix for PCA

% Remove self-connections
FC_group_mean(1:size(FC_group_mean, 1)+1:end) = 0;

% Remove parcels that were excluded from the main 998-node analysis
FC_cleaned = FC_group_mean;
FC_cleaned(remove_idx, :) = [];
FC_cleaned(:, remove_idx) = [];

% Keep only positive functional connectivity values
FC_cleaned(FC_cleaned < 0) = 0;

%% Extract the principal functional gradient

[coeff_zero_lag_FC, ~, ~, ~, ~] = pca(FC_cleaned);

% The first principal component is used as the principal functional gradient
hierarchy_index = coeff_zero_lag_FC(:, 1);

end
