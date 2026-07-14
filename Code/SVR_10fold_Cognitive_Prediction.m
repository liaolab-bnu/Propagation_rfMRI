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

%%
function [Corr, FeatureIndex, PredictedScore, Corr_raw, PredictedScore_raw, Y_Scores_resid] = ...
    SVR_10fold_Cognitive_Prediction(X_Features, Y_Scores, pthresh, Covariates, cv)
%SVR_LOOCV_PREDICTION_20251216NEW Cross-validated SVR prediction.
%
% This function performs K-fold cross-validated support vector regression
% with strict within-fold covariate regression, feature standardization,
% univariate feature selection, and linear-kernel SVR prediction.
%
% Inputs:
%   X_Features - N x P feature matrix
%   Y_Scores   - N x 1 behavioral score vector
%   pthresh    - p-value threshold for training-fold univariate feature selection
%   Covariates - N x K covariate matrix; use [] if no covariates are used
%   cv         - cvpartition object; if empty, a 10-fold partition is created
%
% Outputs:
%   Corr               - Out-of-fold prediction correlation in residual space
%   FeatureIndex       - Cell array storing selected feature indices for each subject
%   PredictedScore     - Out-of-fold predicted residual scores
%   Corr_raw           - Out-of-fold prediction correlation in raw score space
%   PredictedScore_raw - Out-of-fold predicted raw scores after adding covariate effects back
%   Y_Scores_resid     - Test-fold residualized behavioral scores
%
% Methodological notes:
%   1. Covariate regression is performed strictly within each training fold.
%      Regression coefficients are estimated using the training set only and
%      then applied to both training and test data.
%   2. Feature standardization uses only training-set mean and standard
%      deviation within each fold.
%   3. Univariate feature selection is performed only in the training set.
%   4. The function does not reset the random seed internally. This is
%      important when the function is called inside an external permutation
%      loop or parfor loop.

%% Basic information and preallocation

nSubj = size(X_Features, 1);

FeatureIndex       = cell(nSubj, 1);
PredictedScore     = zeros(nSubj, 1);   % Predicted residual scores
PredictedScore_raw = zeros(nSubj, 1);   % Predicted raw scores after adding covariate effects back
Y_Scores_resid     = zeros(nSubj, 1);   % Test-fold residualized behavioral scores

Y_raw = Y_Scores(:);

hasCov = exist('Covariates', 'var') && ~isempty(Covariates);

% Cross-validation partition

% Use the externally provided cvpartition whenever available to ensure that
% real prediction and permutation testing use exactly the same folds.
% Do not set rng inside this function.
if nargin < 5 || isempty(cv)
    cv = cvpartition(nSubj, 'KFold', 10);
end

%% K-fold cross-validation

% The CV loop is kept serial to avoid nested parallelization when this
% function is called inside an outer parfor loop during permutation testing.
for k = 1:cv.NumTestSets

    idxTrain = training(cv, k);
    idxTest  = test(cv, k);

    X_train_raw = X_Features(idxTrain, :);
    X_test_raw  = X_Features(idxTest,  :);

    Y_train_raw = Y_raw(idxTrain);
    Y_test_raw  = Y_raw(idxTest);

    % Within-fold covariate regression

    if hasCov
        Cov_train = Covariates(idxTrain, :);
        Cov_test  = Covariates(idxTest,  :);

        % Demean covariates using training-set means only
        cov_mean = mean(Cov_train, 1);
        Cov_train_dm = bsxfun(@minus, Cov_train, cov_mean);
        Cov_test_dm  = bsxfun(@minus, Cov_test,  cov_mean);

        Z_train = [ones(sum(idxTrain), 1), Cov_train_dm];
        Z_test  = [ones(sum(idxTest),  1), Cov_test_dm];

        % Residualize features using training-set covariate coefficients
        B_X = Z_train \ X_train_raw;
        X_train = X_train_raw - Z_train * B_X;
        X_test  = X_test_raw  - Z_test  * B_X;

        % Residualize behavioral scores using training-set covariate coefficients
        b_y = Z_train \ Y_train_raw;
        Y_train = Y_train_raw - Z_train * b_y;
        Y_test  = Y_test_raw  - Z_test  * b_y;

        Y_Scores_resid(idxTest) = Y_test;

    else
        X_train = X_train_raw;
        X_test  = X_test_raw;
        Y_train = Y_train_raw;
        Y_test  = Y_test_raw;

        Y_Scores_resid(idxTest) = Y_test;
    end

    % Standardize features using training-set statistics

    MeanValue = mean(X_train, 1);
    STD = std(X_train, 0, 1);
    STD(STD <= 0) = eps;

    TrainData = bsxfun(@rdivide, bsxfun(@minus, X_train, MeanValue), STD);
    TestData  = bsxfun(@rdivide, bsxfun(@minus, X_test,  MeanValue), STD);

    % Training-fold univariate feature selection

    [~, p] = corr(TrainData, Y_train, 'rows', 'complete');
    selected_features = find(p < pthresh);
    FeatureIndex_local = selected_features;

    % Train linear-kernel SVR and predict residual scores

    if isempty(selected_features)
        yhat_resid = repmat(mean(Y_train), sum(idxTest), 1);
    else
        TrainData_selected = TrainData(:, selected_features);
        TestData_selected  = TestData(:,  selected_features);

        try
            Mdl = fitrsvm(TrainData_selected, Y_train, ...
                          'KernelFunction', 'linear', ...
                          'Standardize', false, ...
                          'BoxConstraint', 1, ...
                          'Epsilon', 0.1);

            yhat_resid = predict(Mdl, TestData_selected);

        catch ME
            warning('SVR training failed in fold %d: %s. Using the training-set mean as prediction.', ...
                k, ME.message);

            yhat_resid = repmat(mean(Y_train), sum(idxTest), 1);
        end
    end

    PredictedScore(idxTest, 1) = yhat_resid;

    % Convert residual predictions back to raw-score space

    % The covariate effect is added back using the training-fold coefficient
    % b_y, which preserves strict separation between training and test data.
    if hasCov
        PredictedScore_raw(idxTest, 1) = yhat_resid + Z_test * b_y;
    else
        PredictedScore_raw(idxTest, 1) = yhat_resid;
    end

    % Store selected feature indices for each test subject

    test_ids = find(idxTest);

    for ii = 1:numel(test_ids)
        FeatureIndex{test_ids(ii)} = FeatureIndex_local;
    end
end

%% Prediction performance

Corr     = corr(PredictedScore,     Y_Scores_resid, 'rows', 'complete');
Corr_raw = corr(PredictedScore_raw, Y_raw,          'rows', 'complete');

end
