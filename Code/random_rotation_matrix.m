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

%% Random three-dimensional rotation matrix
% This function generates a random proper orthogonal rotation matrix for
% spherical spin permutation analyses.
%
% Main analysis steps:
%   1. Generate a 3 x 3 matrix of standard normal random values.
%   2. Apply QR decomposition to obtain an orthogonal matrix.
%   3. Correct the signs of the orthogonal basis vectors.
%   4. Enforce a determinant of +1 to obtain a proper rotation.
%
% Notes:
%   The random seed is not set inside this function. It should be controlled
%   by the calling function to ensure reproducibility.

%%
function R = random_rotation_matrix()
%RANDOM_ROTATION_MATRIX Generate a random 3D rotation matrix.
%
% Output
% ------
% R : 3 x 3
%     Proper rotation matrix with det(R) = +1.

    [Q, Rtmp] = qr(randn(3));

    d = sign(diag(Rtmp));
    d(d == 0) = 1;

    Q = Q * diag(d);

    if det(Q) < 0
        Q(:, 1) = -Q(:, 1);
    end

    R = Q;
end