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

%% SVR prediction of behavioral scores from propagation features
% This script performs 10-fold cross-validated SVR prediction for multiple
% behavioral scores using subject-level propagation probability matrices.
%
% Main analysis steps:
%   1. Load behavioral scores.
%   2. Load subject inclusion IDs after motion-quality filtering.
%   3. Compute mean framewise displacement across four resting-state runs.
%   4. Load subject-level propagation probability matrices and vectorize them.
%   5. Load age information and align all data by subject ID.
%   6. Run 10-fold SVR prediction with covariate regression.
%   7. Run permutation testing for each behavioral score.
%   8. Save all prediction and permutation results.
%
% Required input files:
%   - HCPbehavior5IC.csv
%   - keep_subjID_final.mat
%   - Motion_QC_REST1_REST2_REST3_REST4_summary.csv
%   - Propagation_probability_matrix_each_subject.mat
%   - age_file.csv
%
% Required function:
%   - SVR_LOOCV_Prediction_20251216new.m
%
% Notes:
%   The behavior table is kept as a table to preserve subject IDs and avoid
%   type-conversion issues between ID columns and numeric score columns.

%%
clear;
clc;
close all;

analysis_timer = tic;

% Configuration
data_dir = pwd;
behavior_file = fullfile(data_dir, 'HCPbehaviorscores_data.csv');
keep_file     = fullfile(data_dir, 'Keep_subjID_final.mat');
fd_file       = fullfile(data_dir, 'Motion_QC_REST1_REST2_REST3_REST4_summary.csv');
feature_file  = fullfile(data_dir, 'Propagation_probability_matrix_each_subject.mat');
age_file      = fullfile(data_dir, 'Age_file.csv');

result_file = fullfile(data_dir, 'SVR_10fold_results_allScores.mat');

% Feature-selection threshold used within each training fold
pthresh = 0.01;

% Behavioral score columns in the behavior table
score_cols = 2:6;
n_scores = numel(score_cols);

% Cross-validation and permutation settings
K = 10;
n_permutations = 10000;
num_workers = 24;

%% Check required input files
required_files = {behavior_file, keep_file, fd_file, feature_file, age_file};

for i_file = 1:numel(required_files)
    if ~exist(required_files{i_file}, 'file')
        error('Required input file not found: %s', required_files{i_file});
    end
end

%% Load behavioral scores
behavior_tbl = readtable(behavior_file);
% The first column is assumed to contain subject IDs.
behID_all = string(behavior_tbl{:, 1});

%% Load subject IDs retained after motion-quality filtering
load(keep_file, 'keep_subjID_final');
keepID = string(keep_subjID_final(:));

%% Load motion-quality information and compute mean FD
FD_tbl = readtable(fd_file);
% Extract subject IDs
FD_ID = string(FD_tbl.SubID);

% Compute mean FD across four resting-state runs
meanFD_all = mean([ ...
    FD_tbl.meanFD_REST1, ...
    FD_tbl.meanFD_REST2, ...
    FD_tbl.meanFD_REST3, ...
    FD_tbl.meanFD_REST4 ...
], 2);

% Extract mean FD for the retained subjects
[isMember, loc] = ismember(keepID, FD_ID);

if any(~isMember)
    missingID = keepID(~isMember);
    error('The following subject IDs were not found in the FD table:\n%s', ...
        strjoin(missingID, ', '));
end

Covariates_FD = meanFD_all(loc);

% Confirm that FD order matches the retained subject ID order
FD_ID_filtered = FD_ID(loc);

if ~all(FD_ID_filtered == keepID)
    error('FD subject order does not match keepID order.');
end

fprintf('Covariates_FD computed. Size: %d x %d\n', size(Covariates_FD));

%% Load and vectorize subject-level propagation probability matrices
load(feature_file, 'Propagation_probability_matrix_each_subject');

% Propagation_probability_matrix_each_subject is expected to be
% nROI x nROI x nSubj.
[nROI, ~, nSubj] = size(Propagation_probability_matrix_each_subject);
X_Features = zeros(nSubj, nROI * nROI);
for i_sub = 1:nSubj
    mat = Propagation_probability_matrix_each_subject(:, :, i_sub);
    X_Features(i_sub, :) = mat(:)';
end
fprintf('Feature matrix size: %d x %d\n', size(X_Features));
% Clear large temporary variables
clear Propagation_probability_matrix_each_subject mat;

%% Load age information
ageTbl = readtable(age_file);
% The first two columns are assumed to be subject ID and age.
ageTbl = ageTbl(:, 1:2);
ageTbl.Properties.VariableNames = {'ID', 'Age'};
ageTbl.ID = string(ageTbl.ID);

% Keep behavior-table subject order before intersecting with retained IDs.
behID_table = table(behID_all, 'VariableNames', {'ID'});
% Left join preserves the behavior-table subject order.
merged = outerjoin(behID_table, ageTbl, ...
    'Keys', 'ID', ...
    'MergeKeys', true, ...
    'Type', 'left');

Age_for_behavior = merged.Age;
nMissing = sum(ismissing(Age_for_behavior));
fprintf('Number of subjects without matched age: %d\n', nMissing);
Covariates_Age = Age_for_behavior;

%% Align behavior, age, FD, and feature data by subject ID
% Retained subjects may not all have behavioral data. Use the intersection
% between retained IDs and behavior-table IDs, then apply the corresponding
% indices to all modalities.
[commonID, ia, ib] = intersect(keepID, behID_all);

fprintf('Number of subjects after motion-quality filtering: %d\n', length(keepID));
fprintf('Number of subjects with behavioral data: %d\n', length(commonID));

% Synchronize all data matrices and covariates.
behavior_selected_tbl = behavior_tbl(ib, :);
Covariates_Age = Covariates_Age(ib);
Covariates_FD = Covariates_FD(ia);
X_Features = X_Features(ia, :);
% Update sample size.
nSubj = length(commonID);

fprintf('Final sample size used for modeling: %d\n', nSubj);

% Consistency checks
assert(height(behavior_selected_tbl) == nSubj);
assert(size(Covariates_Age, 1) == nSubj);
assert(size(Covariates_FD, 1) == nSubj);
assert(size(X_Features, 1) == nSubj);

%% Build covariate matrix
% Covariates include age and mean FD across four resting-state runs.
Covariates = [Covariates_Age, Covariates_FD];

% Initialize result containers

Corr_cell               = cell(n_scores, 1);
FeatureIndex_cell       = cell(n_scores, 1);
PredictedScore_cell     = cell(n_scores, 1);

Corr_raw_cell           = cell(n_scores, 1);
PredictedScore_raw_cell = cell(n_scores, 1);

perm_corrs_cell         = cell(n_scores, 1);
p_value_cell            = cell(n_scores, 1);

% Check covariate dimensions

hasCov = exist('Covariates', 'var') && ~isempty(Covariates);

if ~exist('Covariates', 'var')
    Covariates = [];
end

if hasCov && size(Covariates, 1) ~= nSubj
    error('The number of rows in Covariates does not match X_Features.');
end

% Create 10-fold cross-validation partition

% The random seed is fixed once here for reproducible fold assignment.
% The prediction function itself should not reset the random seed.
rng(1);
cv = cvpartition(nSubj, 'KFold', K);

fprintf('Running SVR 10-fold CV and permutation testing for behavior columns %s.\n', ...
    mat2str(score_cols));
fprintf('Feature matrix: %d x %d, KFold = %d, n_permutations = %d, workers = %d\n', ...
    nSubj, size(X_Features, 2), K, n_permutations, num_workers);

% Start parallel pool

poolobj = gcp('nocreate');

if isempty(poolobj)
    parpool('local', num_workers);
elseif poolobj.NumWorkers ~= num_workers
    delete(poolobj);
    parpool('local', num_workers);
end

% Run prediction and permutation testing for each behavioral score

for i_score = 1:n_scores

    this_col = score_cols(i_score);

    fprintf('\n=========================\n');
    fprintf('Processing behavioral variable %d / %d, column %d in behavior table\n', ...
        i_score, n_scores, this_col);
    fprintf('=========================\n');

    % Raw behavioral score
    Y_Scores_raw = table2array(behavior_selected_tbl(:, this_col));
    Y_Scores_raw = Y_Scores_raw(:);

    % Real 10-fold CV prediction

    [Corr_resid, FeatureIndex, PredictedScore_resid, Corr_raw, PredictedScore_raw, ~] = ...
        SVR_10fold_Cognitive_Prediction( ...
        X_Features, Y_Scores_raw, pthresh, Covariates, cv);

    Corr_cell{i_score}               = Corr_resid;
    FeatureIndex_cell{i_score}       = FeatureIndex;
    PredictedScore_cell{i_score}     = PredictedScore_resid;

    Corr_raw_cell{i_score}           = Corr_raw;
    PredictedScore_raw_cell{i_score} = PredictedScore_raw;

    % Permutation testing

    perm_corrs = zeros(n_permutations, 1);

    parfor i_perm = 1:n_permutations

        % Shuffle raw behavioral scores to break subject-level pairing.
        Y_permuted = Y_Scores_raw(randperm(nSubj));

        % The prediction function performs covariate regression within each
        % training fold.
        perm_corrs(i_perm) = SVR_LOOCV_Prediction_20251216new( ...
            X_Features, Y_permuted, pthresh, Covariates, cv);
    end

    % One-tailed permutation p-value.
    p_value = (sum(perm_corrs >= Corr_resid) + 1) / ...
        (n_permutations + 1);

    perm_corrs_cell{i_score} = perm_corrs;
    p_value_cell{i_score}    = p_value;

    fprintf('Behavior column %d: Corr_resid = %.4f, Corr_raw = %.4f, permutation p = %.4f\n', ...
        this_col, Corr_resid, Corr_raw, p_value);
end

% Shut down parallel pool

delete(gcp('nocreate'));
fprintf('\nAll behavioral variables completed.\n');
fprintf('Total elapsed time: %.2f seconds\n', toc(analysis_timer));

%% Save results

save(result_file, ...
     'score_cols', 'pthresh', 'Covariates', 'K', ...
     'n_permutations', 'num_workers', ...
     'Corr_cell', 'FeatureIndex_cell', ...
     'PredictedScore_cell', ...
     'Corr_raw_cell', 'PredictedScore_raw_cell', ...
     'perm_corrs_cell', 'p_value_cell', ...
     'commonID');

fprintf('Results saved to: %s\n', result_file);
