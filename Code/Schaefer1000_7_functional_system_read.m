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

%% Read Schaefer-1000 seven-network functional system labels
% This script reads the parcel names from the Schaefer2018 1000-parcel,
% seven-network annotation information file and extracts the functional
% system assignment of each cortical parcel.
%
% Main analysis steps:
%   1. Read parcel information from the Schaefer annotation information file.
%   2. Extract the functional system identifier from each parcel name.
%   3. Generate functional system labels for all Schaefer-1000 parcels.
%   4. Remove two parcel entries to match the 998-node analysis space.
%   5. Define abbreviated functional system names and visualization colors.
%
% Required input file:
%   - Schaefer2018_1000Parcels_7Networks_order_info.txt
%
% Main output variables:
%   - Networks7_idx_Schaefer1000
%       Functional system label for each retained cortical parcel.
%
%   - unique_systems_name
%       Abbreviated names of the seven cortical functional systems.
%
%   - colors7
%       7 x 3 RGB color matrix used for functional system visualization.
%
%   - system_summary
%       Table containing the number of parcels assigned to each system.
%
% Notes:
%   The input information file is expected to contain six whitespace-
%   separated entries for each parcel, with the parcel name appearing as
%   the first entry.
%
%   The original analysis removes entries 533 and 903 from the functional
%   system label vector. These indices are preserved here to maintain
%   consistency with the original computation.
%
%   The input path is defined relative to the repository root. The expected
%   repository structure is:
%
%       Codes/Utilities/
%           Schaefer1000_7_functional_system_read.m
%
%       Data/Parcellations/
%           Schaefer2018_1000Parcels_7Networks_order_info.txt

%% Define project-relative paths

script_dir = fileparts(mfilename('fullpath'));
project_dir = fileparts(fileparts(script_dir));

parcellation_dir = fullfile(project_dir, 'Data', 'Parcellations');
filename = fullfile( ...
    parcellation_dir, ...
    'Schaefer2018_1000Parcels_7Networks_order_info.txt');
if ~exist(filename, 'file')
    error('Schaefer parcel information file not found: %s', filename);
end

% Read parcel information
fid = fopen(filename, 'r');
if fid == -1
    error('Unable to open the parcel information file: %s', filename);
end

% Ensure that the file is closed when the script finishes or encounters
% an error.
file_cleanup = onCleanup(@() fclose(fid));
roi_names = textscan(fid, '%s');
roi_names = roi_names{1};

% Check the input structure
entries_per_roi = 6;
if mod(numel(roi_names), entries_per_roi) ~= 0
    error(['Unexpected structure in the parcel information file. ' ...
           'The total number of entries is not divisible by %d.'], ...
           entries_per_roi);
end

num_rois = numel(roi_names) / entries_per_roi;
fprintf('Number of parcels read from the annotation file: %d\n', num_rois);

% Extract functional system names
functional_systems = cell(num_rois, 1);
for i = 1:num_rois
    % The first entry in each six-entry parcel record contains the ROI name.
    roi_full_name = roi_names{(i - 1) * entries_per_roi + 1};
    % Example parcel names are separated using underscores.
    tokens = strsplit(roi_full_name, '_');
    if numel(tokens) >= 3
        % The third component represents the functional system identifier.
        functional_systems{i} = tokens{3};
    else
        functional_systems{i} = 'Unknown';
    end
end

% Generate functional system labels
[unique_systems_name_original, ~, Networks7_idx_Schaefer1000] = ...
    unique(functional_systems);
system_counts = accumarray(Networks7_idx_Schaefer1000, 1);
system_summary = table( ...
    unique_systems_name_original, ...
    system_counts, ...
    'VariableNames', {'Functional_System', 'Num_ROIs'});

disp(system_summary);
% Remove parcel entries excluded from the original analysis

removed_label_indices = [533, 903];
if any(removed_label_indices > numel(Networks7_idx_Schaefer1000))
    error('A parcel-removal index exceeds the number of available parcels.');
end

Networks7_idx_Schaefer1000(removed_label_indices) = [];
fprintf('Number of retained functional system labels: %d\n', ...
    numel(Networks7_idx_Schaefer1000));

% Define functional system visualization colors

colors7 = [
    255, 165,   0;    % Frontoparietal network
    240,  20,  60;    % Default-mode network
     14, 139,  14;    % Dorsal attention network
    255, 239, 183;    % Limbic network
    215, 135, 255;    % Ventral attention network
     70, 130, 180;    % Somatomotor network
    128,   0, 128     % Visual network
    ] / 255;

% Define abbreviated functional system names
unique_systems_name = {
    'FPN'
    'DMN'
    'DAN'
    'LIM'
    'VAN'
    'SOM'
    'VIS'
    };

% Final checks
if numel(unique_systems_name) ~= 7
    error('The functional system name list must contain seven systems.');
end

if ~isequal(size(colors7), [7, 3])
    error('colors7 must be a 7 x 3 RGB matrix.');
end

if any(Networks7_idx_Schaefer1000 < 1 | ...
       Networks7_idx_Schaefer1000 > 7)
    error('Functional system labels must contain values from 1 to 7.');
end

fprintf('Schaefer functional system information loaded successfully.\n');