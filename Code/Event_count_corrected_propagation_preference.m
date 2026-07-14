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

%% Event-count-corrected propagation preference
% This script computes propagation preference after correcting for
% node-wise event count using ordinary least-squares regression.
%
% Required input variables:
%   - FIG2A_Propagation_probability_matrix : nNode x nNode propagation probability matrix
%   - real_group_event_count               : nNode x 1 group-level event count
%
% Main output variables:
%   - propagation_preference_residual_raw  : nNode x 1 residualized propagation preference
%   - propagation_preference_residual_raw_1000 : 1000 x 1 vector with removed parcels reinserted as zeros
%
% Notes:
%   The original Schaefer-1000 parcellation contains 1000 parcels.
%   Parcels 555 and 908 were removed in the main analysis, resulting in
%   a 998-node propagation matrix. Here, zeros are inserted back into
%   positions 555 and 908 for BrainNet Viewer visualization.

clc

%% Prepare input variables

load('path\FIG2A_Propagation_probability_matrix.mat');
load('path\Real_group_event_count.mat');

P = double(FIG2A_Propagation_probability_matrix);
E = double(real_group_event_count(:));

nNode = size(P, 1);

%% Remove diagonal entries

P_no_diag = P;
P_no_diag(1:nNode+1:end) = 0;

%% Compute mean outgoing and incoming propagation probabilities

outgoing_mean = mean(P_no_diag, 2);
incoming_mean = mean(P_no_diag, 1)';

%% Compute propagation preference as outgoing / incoming ratio

propagation_ratio = outgoing_mean ./ incoming_mean;

%% Select valid nodes

valid_idx = isfinite(E) & ...
            isfinite(propagation_ratio) & ...
            E > 0 & ...
            outgoing_mean > 0 & ...
            incoming_mean > 0;

x = E(valid_idx);
y = propagation_ratio(valid_idx);

%% Regress propagation preference on event count

% Ordinary least-squares model:
%   propagation_ratio = beta0 + beta1 * event_count + residual

X = [ones(numel(x), 1), x];

beta = X \ y;

y_hat = X * beta;
residual = y - y_hat;

%% Map residuals back to the full 998-node analysis space

propagation_preference_residual_raw = NaN(nNode, 1);
propagation_preference_residual_raw(valid_idx) = residual;

%% Reinsert removed parcels for Schaefer-1000 visualization

% Insert zero values at parcel positions 555 and 908.
% This restores the vector from 998 nodes to 1000 parcels for BrainNet Viewer.

propagation_preference_residual_raw_1000 = [ ...
    propagation_preference_residual_raw(1:554); ...
    0; ...
    propagation_preference_residual_raw(555:907); ...
    0; ...
    propagation_preference_residual_raw(908:end)];

%% BrainNet Viewer visualization

