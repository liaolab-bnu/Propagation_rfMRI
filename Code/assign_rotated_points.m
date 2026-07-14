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

function idx_local = assign_rotated_points(rotated_xyz, ref_xyz, method)
%ASSIGN_ROTATED_POINTS Assign rotated points to reference points.
%
% Inputs
% ------
% rotated_xyz : N x 3
%     Rotated spherical coordinates.
%
% ref_xyz : N x 3
%     Original spherical coordinates.
%
% method : char
%     'nearest' or 'hungarian'.
%
% Output
% ------
% idx_local : N x 1
%     For each rotated point, matched reference point index.

    rotated_xyz = rotated_xyz ./ vecnorm(rotated_xyz, 2, 2);
    ref_xyz     = ref_xyz     ./ vecnorm(ref_xyz, 2, 2);

    N = size(ref_xyz, 1);

    % On unit sphere, maximizing dot product equals minimizing angular distance.
    similarity = rotated_xyz * ref_xyz';

    switch lower(method)

        case 'nearest'
            % Fast nearest-neighbor assignment.
            % Allows duplicate matches.
            [~, idx_local] = max(similarity, [], 2);

        case 'hungarian'
            % One-to-one assignment.
            % Requires Optimization Toolbox function matchpairs.
            if exist('matchpairs', 'file') ~= 2
                error('method = hungarian requires MATLAB matchpairs function.');
            end

            cost = 1 - similarity;

            % Maximum possible cost on unit sphere is 2.
            pairs = matchpairs(cost, 2 + eps);

            idx_local = nan(N, 1);
            idx_local(pairs(:, 1)) = pairs(:, 2);

            if any(isnan(idx_local))
                error('Hungarian matching failed: not all points were assigned.');
            end

        otherwise
            error('Unknown method. Use nearest or hungarian.');
    end

    idx_local = double(idx_local(:));
end