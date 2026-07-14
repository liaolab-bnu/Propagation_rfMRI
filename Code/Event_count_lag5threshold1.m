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

%% HCP 7T event-count extraction
% This script extracts upward-crossing events from HCP 7T resting-state
% fMRI time series and computes node-wise event counts at the group level.
%
% Main parameters:
%   - Event threshold: z > 1.0
%   - Temporal window: 5 TRs
%   - Removed ROIs: 555 and 908
%
% Note:
% The temporal_window variable is retained here for naming consistency with
% downstream propagation analyses. The event-count extraction itself does
% not directly use temporal_window.

clear;
clc;
close all;

%% ------------------------------------------------------------------------
% Data paths
% -------------------------------------------------------------------------

% Folder containing REST*_MTC_20250331.mat files.
% Modify this path before running the script.
data_dir = 'path\path\';

REST_files = { ...
    fullfile(data_dir, 'REST1_MTC_20250331.mat'), ...
    fullfile(data_dir, 'REST2_MTC_20250331.mat'), ...
    fullfile(data_dir, 'REST3_MTC_20250331.mat'), ...
    fullfile(data_dir, 'REST4_MTC_20250331.mat')};

% Subject-selection files
sublist_file = 'Sublist173.mat';
keep_file    = 'keep_subjID_final.mat';

% Output filename
out_mat = 'HCP7T_event_count_lag5threshold1.mat';

%% ------------------------------------------------------------------------
% Analysis parameters
% -------------------------------------------------------------------------

event_threshold = 1.0;          % Event threshold: z > 1.0
remove_idx      = [555, 908];   % Removed ROIs
temporal_window = 5;            % Propagation temporal window, in TRs
% num_null      = 1000;         % Number of null-model iterations
% num_workers   = 48;           % Number of parallel workers
base_seed       = 20260526;     % Random seed for reproducibility

%% ------------------------------------------------------------------------
% File checks
% -------------------------------------------------------------------------

for k = 1:numel(REST_files)
    if ~exist(REST_files{k}, 'file')
        error('REST file not found: %s', REST_files{k});
    end
end

if ~exist(sublist_file, 'file')
    error('Sublist file not found: %s', sublist_file);
end

if ~exist(keep_file, 'file')
    error('keep_subjID_final file not found: %s', keep_file);
end

%% ------------------------------------------------------------------------
% MODULE 1. Load subject-selection information
%
% Inputs:
%   - Sublist173
%   - keep_subjID_final
%
% Outputs:
%   - subj_idx_keep: indices of retained subjects among the original
%                    173 subjects
%   - num_subjects_keep: number of retained subjects, e.g., 153 or 157
% -------------------------------------------------------------------------

load(sublist_file, 'Sublist173'); % SubjectID
load(keep_file, 'keep_subjID_final');%  SubjectID with head motion control

Sublist173 = Sublist173(:);
keep_subjID_final = keep_subjID_final(:);

[is_found, subj_idx_keep] = ismember(keep_subjID_final, Sublist173);

if ~all(is_found)
    missing_subj = keep_subjID_final(~is_found);
    disp('The following subjects were not found in Sublist173:');
    disp(missing_subj);
    error('Some keep_subjID_final subjects are missing from Sublist173.');
end

num_subjects_keep = numel(subj_idx_keep);

fprintf('\nNumber of retained subjects = %d\n', num_subjects_keep);

%% ------------------------------------------------------------------------
% MODULE 2. Extract upward-crossing event sequences
%
% Main purpose:
%   - For each REST run, subject, and node, extract upward-crossing events
%     above the z-score threshold.
%
% Inputs:
%   - REST_files
%   - subj_idx_keep
%   - event_threshold
%   - remove_idx
%
% Outputs:
%   - event_seq_all:
%       nodes x timepoints x retained_subjects x REST
%       logical array; true indicates an upward-crossing event
%   - event_count_each_subject_REST:
%       nodes x retained_subjects x REST
% -------------------------------------------------------------------------

fprintf('\nMODULE 2: Extracting upward-crossing event sequences...\n');

num_REST = numel(REST_files);

% Load the first REST file to determine data dimensions
tmp = load(REST_files{1}, 'MTC');
MTC_tmp = tmp.MTC;

[num_timepoints, num_nodes_original] = size(MTC_tmp{1});
num_nodes = num_nodes_original - numel(remove_idx);

clear tmp MTC_tmp;

event_seq_all = false(num_nodes, num_timepoints, num_subjects_keep, num_REST);
event_count_each_subject_REST = zeros(num_nodes, num_subjects_keep, num_REST);

for rest_id = 1:num_REST

    fprintf('  Processing REST%d...\n', rest_id);

    S = load(REST_files{rest_id}, 'MTC');
    MTC = S.MTC;

    if numel(MTC) ~= numel(Sublist173)
        error('Number of subjects in MTC does not match Sublist173 for REST%d.', rest_id);
    end

    for kk = 1:num_subjects_keep

        subj_original_idx = subj_idx_keep(kk);

        BOLD = MTC{subj_original_idx};       % timepoints x original_nodes
        BOLD(:, remove_idx) = [];            % timepoints x 998

        if size(BOLD, 1) ~= num_timepoints
            error('Unexpected number of timepoints in REST%d subject %d.', rest_id, kk);
        end

        if size(BOLD, 2) ~= num_nodes
            error('Unexpected number of nodes after removing ROIs.');
        end

        % Z-score normalization along time for each node
        BOLD_z = zscore(double(BOLD), 0, 1);
        BOLD_z(~isfinite(BOLD_z)) = 0;

        % Suprathreshold binary sequence: timepoints x nodes
        supra = BOLD_z > event_threshold;

        % Upward crossing.
        % To remain consistent with the original code, the first and last
        % time points are excluded.
        event_binary = false(num_timepoints, num_nodes);
        event_binary(2:num_timepoints-1, :) = ...
            supra(2:num_timepoints-1, :) & ~supra(1:num_timepoints-2, :);

        % Store as nodes x timepoints
        event_seq_all(:, :, kk, rest_id) = event_binary';

        % Event count: nodes x 1
        event_count_each_subject_REST(:, kk, rest_id) = sum(event_binary, 1)';
    end

    clear S MTC BOLD BOLD_z supra event_binary;
end

fprintf('  Event sequence size: %d nodes x %d timepoints x %d subjects x %d runs\n', ...
    size(event_seq_all, 1), size(event_seq_all, 2), ...
    size(event_seq_all, 3), size(event_seq_all, 4));

%% ------------------------------------------------------------------------
% MODULE 3. Compute group-level node-wise event count
%
% Main purpose:
%   - Compute the average event count for each node across all retained
%     subjects and all REST runs.
%
% Input:
%   - event_count_each_subject_REST: nodes x subjects x REST
%
% Outputs:
%   - individual_mean_event_count: nodes x subjects
%   - real_group_event_count: nodes x 1
% -------------------------------------------------------------------------

fprintf('\nMODULE 3: Computing group-level node-wise event count...\n');

X_count = double(event_count_each_subject_REST);

individual_mean_event_count = mean(X_count, 3);              % nodes x subjects
real_group_event_count = mean(individual_mean_event_count, 2); % nodes x 1

fprintf('  Group event count size: %d x %d\n', ...
    size(real_group_event_count, 1), size(real_group_event_count, 2));

%% ------------------------------------------------------------------------
% MODULE 4. Save outputs
% -------------------------------------------------------------------------

save(out_mat, ...
    'event_seq_all', ...
    'event_count_each_subject_REST', ...
    'individual_mean_event_count', ...
    'real_group_event_count', ...
    'event_threshold', ...
    'remove_idx', ...
    'temporal_window', ...
    'base_seed', ...
    'REST_files', ...
    'sublist_file', ...
    'keep_file', ...
    'subj_idx_keep', ...
    'num_subjects_keep', ...
    '-v7.3');

fprintf('\nSaved event-count results to: %s\n', out_mat);
