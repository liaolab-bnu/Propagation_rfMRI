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

%% Compute node-to-node propagation probability from resting-state time series
% This script computes subject-level and group-level propagation probability
% matrices from HCP 7T resting-state BOLD time series parcellated by the
% Schaefer-1000 atlas.
%
% Main analysis steps:
%   1. Load resting-state time series stored in MTC.
%   2. Remove two excluded Schaefer parcels.
%   3. Detect suprathreshold events for each node.
%   4. Extract upward-crossing event time points.
%   5. For each source-node event, count target-node events within a forward
%      temporal window.
%   6. Normalize each source row by the number of source-node events.
%   7. Save subject-level and group-level propagation probability matrices.
%
% Required input file:
%   - REST1_MTC_20250331.mat  HCP 7T resting-state BOLD time course
%
% Required variable in input file:
%   - MTC : cell array, one cell per subject.
%           Each cell should be timepoints x nodes.
%
% Main output variables:
%   - NEW_activation_count_sum_REST1
%   - sum_NEW_activation_count_sum_group_xiangdui_REST1
%   - lag_frame
%   - event_threshold
%
% Notes:
%   The original analysis used a 998-node matrix after excluding parcels
%   555 and 908 from the Schaefer-1000 atlas.

clear;
clc;
close all;

%% Configuration

data_dir = pwd;

input_file = fullfile(data_dir, 'REST1_MTC_20250331.mat');
output_file = fullfile(data_dir, ...
    'HCP_7T_173Subject_Schaefer998_Propagation_probability_REST1.mat');

num_workers = 24;

event_threshold = 1.0;   % Event threshold in units of standard deviation
lag_frame = 5;           % Forward temporal window in TRs

remove_idx = [555, 908];

%% Check input file

if ~exist(input_file, 'file')
    error('Input file not found: %s', input_file);
end

%% Load resting-state time series

load(input_file, 'MTC');

num_subjects = length(MTC);
[num_timepoints, num_nodes_original] = size(MTC{1});

num_nodes = num_nodes_original - numel(remove_idx);

fprintf('Loaded REST1 time series: %d subjects, %d time points, %d original nodes.\n', ...
    num_subjects, num_timepoints, num_nodes_original);
fprintf('Number of nodes after removing parcels %s: %d\n', ...
    mat2str(remove_idx), num_nodes);

%% Detect suprathreshold events for each subject and node

% new_matrix_all stores suprathreshold binary event sequences:
%   nodes x timepoints x subjects

new_matrix_all = zeros(num_nodes, num_timepoints, num_subjects);

for subj = 1:num_subjects

    BOLD = MTC{subj};                 % timepoints x original_nodes
    BOLD(:, remove_idx) = [];         % timepoints x 998

    BOLD_zscored = zscore(BOLD);      % z-score along time for each node

    new_matrix = zeros(size(BOLD_zscored));

    for node = 1:size(BOLD_zscored, 2)

        time_series = BOLD_zscored(:, node);
        node_std = std(time_series);

        % Mark suprathreshold time points.
        % Since BOLD_zscored has unit variance, this is equivalent to
        % z-scored activity > event_threshold.
        new_matrix(time_series > event_threshold * node_std, node) = 1;
    end

    % Store as nodes x timepoints
    new_matrix_all(:, :, subj) = new_matrix';
end

%% Extract upward-crossing events

% updated_matrix stores upward-crossing event sequences:
%   nodes x timepoints x subjects

[nodes_number, time_points, subjects] = size(new_matrix_all);

updated_matrix = zeros(nodes_number, time_points, subjects);

for subject = 1:subjects
    for node = 1:nodes_number

        % Exclude the first and last time points to avoid boundary issues.
        for t = 2:time_points-1

            if new_matrix_all(node, t, subject) == 1 && ...
               new_matrix_all(node, t-1, subject) == 0

                % Keep only the upward-crossing time point.
                updated_matrix(node, t, subject) = 1;
            end
        end
    end
end

%% Compute subject-level propagation probability matrices

num_nodes = nodes_number;
num_timepoints = time_points;

NEW_activation_count_sum_REST1 = zeros(num_nodes, num_nodes, num_subjects);

%% Start parallel pool

poolobj = gcp('nocreate');

if isempty(poolobj)
    parpool('local', num_workers);
elseif poolobj.NumWorkers ~= num_workers
    delete(poolobj);
    parpool('local', num_workers);
end

%% Count target-node events within the forward temporal window

parfor subject_ID = 1:num_subjects

    fprintf('Processing subject %d / %d\n', subject_ID, num_subjects);

    activation_count = zeros(num_nodes, num_nodes, num_timepoints);
    One_Subject = updated_matrix(:, :, subject_ID);

    for Node_ID = 1:num_nodes

        % Node_ID is the source node.
        for t = 1:num_timepoints

            if One_Subject(Node_ID, t) == 1

                start_time = t;
                end_time = min(num_timepoints, t + lag_frame);

                % Count events in each target node within the forward window.
                for node = 1:num_nodes
                    activation_count(Node_ID, node, t) = ...
                        sum(One_Subject(node, start_time:end_time));
                end
            end
        end
    end

    % Sum across event time points.
    activation_count_sum = squeeze(sum(activation_count, 3));

    % Normalize each source row by the number of source-node events.
    diagonal_elements = diag(activation_count_sum);
    NEW_activation_count_sum_one_subject = activation_count_sum ./ diagonal_elements;

    % Remove self-propagation values.
    for i = 1:size(NEW_activation_count_sum_one_subject, 1)
        NEW_activation_count_sum_one_subject(i, i) = 0;
    end

    NEW_activation_count_sum_REST1(:, :, subject_ID) = ...
        NEW_activation_count_sum_one_subject;
end

%% Shut down parallel pool

delete(gcp('nocreate'));

%% Compute group-level propagation probability matrix

sum_NEW_activation_count_sum_group_REST1 = ...
    mean(NEW_activation_count_sum_REST1, 3);

%% Visualize group-level propagation probability matrix

figure;
imagesc(sum_NEW_activation_count_sum_group_REST1);
xlabel('Target nodes');
ylabel('Source nodes');
title('Group-level propagation probability matrix: REST1');
colorbar;

%% Save results

% Keep the original variable name "lag_frema" for backward compatibility
% with earlier analysis files.
lag_frema = lag_frame;

save(output_file, ...
    'NEW_activation_count_sum_REST1', ...
    'sum_NEW_activation_count_sum_group_REST1', ...
    'lag_frame', ...
    'lag_frema', ...
    'event_threshold', ...
    '-v7.3');

fprintf('Results saved to: %s\n', output_file);
