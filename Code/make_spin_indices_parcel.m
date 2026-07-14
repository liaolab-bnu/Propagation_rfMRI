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

%% Parcel-level spin permutation indices
% This function generates hemisphere-preserving spherical rotations for
% parcellated cortical maps and assigns the rotated coordinates back to the
% original parcels.
%
% Main analysis steps:
%   1. Normalize parcel coordinates to the unit sphere.
%   2. Separate parcels into the left and right hemispheres.
%   3. Generate a random three-dimensional rotation for the left hemisphere.
%   4. Apply the mirrored rotation to the right hemisphere.
%   5. Reassign rotated coordinates to the original parcels.
%   6. Repeat the procedure for the requested number of permutations.
%
% Required functions:
%   - random_rotation_matrix.m
%   - assign_rotated_points.m
%
% Required toolbox:
%   - Optimization Toolbox, when method is set to 'hungarian'
%
% Notes:
%   Nearest-neighbor reassignment is faster but can produce duplicate
%   assignments. Hungarian reassignment enforces one-to-one correspondence.

%%
function spin_idx = make_spin_indices_parcel(sphere_xyz, hemi, n_perm, method, rng_seed)
%MAKE_SPIN_INDICES_PARCEL Generate spin permutation indices for parcellated cortical maps.
%
% Inputs
% ------
% sphere_xyz : N x 3 matrix
%     Spherical coordinates of parcels. Each row is one parcel.
%
% hemi : N x 1 vector
%     Hemisphere label. Use 1 for left hemisphere and 2 for right hemisphere.
%
% n_perm : scalar
%     Number of spin permutations.
%
% method : char
%     'nearest' or 'hungarian'.
%     'nearest' is faster but allows duplicate assignments.
%     'hungarian' enforces one-to-one assignment but is slower and requires matchpairs.
%
% rng_seed : scalar
%     Random seed for reproducibility.
%
% Output
% ------
% spin_idx : N x n_perm matrix
%     Each column contains indices used to generate a spun map:
%     x_spin = x(spin_idx(:, k));

    if nargin < 4 || isempty(method)
        method = 'nearest';
    end

    if nargin < 5 || isempty(rng_seed)
        rng_seed = 1;
    end

    rng(rng_seed);

    sphere_xyz = double(sphere_xyz);
    hemi = double(hemi(:));

    if size(sphere_xyz, 2) ~= 3
        error('sphere_xyz must be N x 3.');
    end

    N = size(sphere_xyz, 1);

    if numel(hemi) ~= N
        error('hemi must have the same number of rows as sphere_xyz.');
    end

    if ~all(ismember(unique(hemi), [1 2]))
        error('hemi must contain only 1 and 2.');
    end

    % Normalize coordinates to unit sphere
    sphere_xyz = sphere_xyz ./ vecnorm(sphere_xyz, 2, 2);

    idx_lh = find(hemi == 1);
    idx_rh = find(hemi == 2);

    xyz_lh = sphere_xyz(idx_lh, :);
    xyz_rh = sphere_xyz(idx_rh, :);

    spin_idx = zeros(N, n_perm, 'uint32');

    % Reflection matrix for right hemisphere
    % This mirrors rotations across the x-axis, similar to the convention used
    % in common spin-test implementations for FreeSurfer-like spheres.
    M = diag([-1 1 1]);

    for k = 1:n_perm

        % Random 3D rotation matrix
        R_lh = random_rotation_matrix();

        % Mirrored rotation for right hemisphere
        R_rh = M * R_lh * M;

        % Rotate coordinates
        xyz_lh_rot = xyz_lh * R_lh';
        xyz_rh_rot = xyz_rh * R_rh';

        % Reassign rotated coordinates back to original parcels
        perm_lh_local = assign_rotated_points(xyz_lh_rot, xyz_lh, method);
        perm_rh_local = assign_rotated_points(xyz_rh_rot, xyz_rh, method);

        spin_idx(idx_lh, k) = uint32(idx_lh(perm_lh_local));
        spin_idx(idx_rh, k) = uint32(idx_rh(perm_rh_local));

        if mod(k, 500) == 0
            fprintf('Generated %d / %d spin permutations.\n', k, n_perm);
        end
    end
end