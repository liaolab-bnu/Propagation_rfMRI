# -*- coding: utf-8 -*-

# =============================================================================
# Code information
# =============================================================================
# Authors:
#   Jiangling Liu^1, Xi Chen^1, Xuhong Liao^1,2,*
#
# Affiliations:
#   1 School of Systems Science, Beijing Normal University,
#     Beijing 100875, China.
#   2 Beijing Key Laboratory of Brain Imaging and Connectomics,
#     Beijing Normal University, Beijing 100875, China.
#
# Corresponding author:
#   Xuhong Liao, Ph.D.
#   School of Systems Science, Beijing Normal University, China.
#   Tel: +86-10-5880-7083
#   E-mail: liaoxuhong@bnu.edu.cn
#
# =============================================================================
# Schaefer-1000 parcel-wise spherical centroid generation
# =============================================================================
# This script computes parcel-wise spherical centroids for the Schaefer2018
# 1000-parcel, seven-network cortical parcellation using the fsaverage
# spherical surfaces and the corresponding FreeSurfer annotation files.
#
# Main analysis steps:
#   1. Load the left- and right-hemisphere fsaverage spherical surfaces.
#   2. Load the corresponding Schaefer2018 annotation files.
#   3. Exclude background and medial-wall labels.
#   4. Compute the mean spherical coordinate of the vertices within each
#      cortical parcel.
#   5. Normalize each parcel centroid to the unit sphere.
#   6. Combine the left and right hemispheres into the Schaefer-1000 space.
#   7. Remove parcels 555 and 908 to generate the 998-parcel representation
#      used in the main analyses.
#   8. Save parcel-wise coordinates, hemisphere labels, parcel names, and
#      quality-control information in MAT and CSV formats.
#
# Required input files:
#   - fsaverage/surf/lh.sphere
#   - fsaverage/surf/rh.sphere
#   - label/lh.Schaefer2018_1000Parcels_7Networks_order.annot
#   - label/rh.Schaefer2018_1000Parcels_7Networks_order.annot
#
# Required Python packages:
#   - NumPy
#   - pandas
#   - NiBabel
#   - SciPy
#
# Main output files:
#   - Schaefer1000_fsaverage_sphere_centroids_7Networks.mat
#   - Schaefer1000_fsaverage_sphere_centroids_7Networks.csv
#
# Main output variables:
#   - sphere_xyz_Schaefer1000
#   - hemi_Schaefer1000
#   - vertex_count_Schaefer1000
#   - roi_names_Schaefer1000
#   - sphere_xyz_Schaefer998
#   - hemi_Schaefer998
#   - vertex_count_Schaefer998
#   - roi_names_Schaefer998
#   - keep_idx998
#   - removed_roi
#   - roi_original_index998
#
# Notes:
#   This script prepares parcel-wise spherical coordinates and hemisphere
#   labels for the custom MATLAB implementation of the spin-based spatial
#   permutation test.
#
#   This script does not perform the final spin test itself.
#
#   Parcels 555 and 908 are removed to match the 998-node cortical space
#   used in the main propagation analyses.
#
#   WORK_DIR is automatically set to the directory containing this script.
# =============================================================================

"""
make_Schaefer1000_sphere_centroids_windows.py

Purpose
-------
Compute the spherical centroid of each parcel in the Schaefer2018
1000-parcel, seven-network cortical parcellation using the fsaverage
spherical surfaces and corresponding FreeSurfer annotation files.

Input files
-----------
1. fsaverage/surf/lh.sphere
2. fsaverage/surf/rh.sphere
3. label/lh.Schaefer2018_1000Parcels_7Networks_order.annot
4. label/rh.Schaefer2018_1000Parcels_7Networks_order.annot

Output files
------------
1. Schaefer1000_fsaverage_sphere_centroids_7Networks.mat
2. Schaefer1000_fsaverage_sphere_centroids_7Networks.csv

Core output variables
---------------------
- sphere_xyz_Schaefer1000 : 1000 x 3 spherical centroid coordinates
- hemi_Schaefer1000       : 1000 x 1 hemisphere labels; 1 = LH, 2 = RH

- sphere_xyz_Schaefer998  : 998 x 3 spherical centroid coordinates
- hemi_Schaefer998        : 998 x 1 hemisphere labels
- keep_idx998             : original Schaefer-1000 parcel indices retained
                            after removing parcels 555 and 908
- removed_roi             : [555; 908]

Notes
-----
The Schaefer annotation files generally contain an additional label named:

    Background+FreeSurfer_Defined_Medial_Wall

Therefore, the annotation file for each hemisphere may contain 501 label
names. This script automatically excludes the background and medial-wall
label and retains the 500 valid cortical parcels in each hemisphere.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import nibabel as nib
from scipy.io import savemat


# =============================================================================
# 1. Set paths
# =============================================================================

# Use the directory containing this script to avoid computer-specific
# absolute paths.
#
# Place the fsaverage/ and label/ directories in the same directory as this
# script.
WORK_DIR = Path(__file__).resolve().parent

lh_sphere_file = WORK_DIR / "fsaverage" / "surf" / "lh.sphere"
rh_sphere_file = WORK_DIR / "fsaverage" / "surf" / "rh.sphere"

lh_annot_file = (
    WORK_DIR
    / "label"
    / "lh.Schaefer2018_1000Parcels_7Networks_order.annot"
)

rh_annot_file = (
    WORK_DIR
    / "label"
    / "rh.Schaefer2018_1000Parcels_7Networks_order.annot"
)

required_files = [
    lh_sphere_file,
    rh_sphere_file,
    lh_annot_file,
    rh_annot_file,
]

for file_path in required_files:
    if not file_path.exists():
        raise FileNotFoundError(f"Cannot find file: {file_path}")

print("All required input files exist.")
print("WORK_DIR:", WORK_DIR)


# =============================================================================
# 2. Utility functions
# =============================================================================

def normalize_rows(x):
    """
    Normalize each row of a coordinate matrix to a unit vector.

    Parameters
    ----------
    x : ndarray, shape = (n, 3)
        Three-dimensional coordinate matrix.

    Returns
    -------
    x_norm : ndarray, shape = (n, 3)
        Row-normalized coordinate matrix.
    """

    norm = np.linalg.norm(x, axis=1, keepdims=True)

    if np.any(norm == 0):
        raise ValueError(
            "Zero-length vector found during row normalization."
        )

    return x / norm


def is_background_or_medial_wall(name):
    """
    Determine whether an annotation label represents background, medial
    wall, or an unknown region.

    A common non-parcel label in the Schaefer annotation files is:

        Background+FreeSurfer_Defined_Medial_Wall

    This label must be excluded because it does not represent a valid
    cortical parcel.
    """

    name_lower = name.lower()

    keywords = [
        "background",
        "medial",
        "wall",
        "unknown",
        "???",
    ]

    return any(keyword in name_lower for keyword in keywords)


def compute_centroid_one_hemi(
    sphere_file,
    annot_file,
    expected_n_parcels,
    hemi_name,
):
    """
    Compute parcel-wise spherical centroids for one hemisphere.

    Parameters
    ----------
    sphere_file : Path
        Path to the lh.sphere or rh.sphere file.

    annot_file : Path
        Path to the corresponding Schaefer2018 annotation file.

    expected_n_parcels : int
        Expected number of valid cortical parcels in the hemisphere.
        For the Schaefer-1000 parcellation, each hemisphere contains
        500 parcels.

    hemi_name : str
        Hemisphere name, either "LH" or "RH".

    Returns
    -------
    centroids : ndarray, shape = (500, 3)
        Parcel-wise spherical centroid coordinates.

    parcel_names : list[str]
        Parcel names after excluding background and medial-wall labels.

    vertex_counts : ndarray, shape = (500,)
        Number of surface vertices assigned to each parcel.
    """

    print(f"\nProcessing {hemi_name} hemisphere")

    # -------------------------------------------------------------------------
    # Read the spherical surface
    # -------------------------------------------------------------------------

    vertices, faces = nib.freesurfer.read_geometry(str(sphere_file))
    vertices = vertices.astype(float)

    # FreeSurfer spherical coordinates generally have a radius of
    # approximately 100. Only the direction is needed for the spin test, so
    # the coordinates are normalized to the unit sphere.
    vertices = normalize_rows(vertices)

    # -------------------------------------------------------------------------
    # Read the annotation file
    # -------------------------------------------------------------------------

    # When orig_ids=False, the labels generally correspond to indices in
    # names:
    #
    #   0     may correspond to the background/medial-wall label
    #   1–500 correspond to valid Schaefer parcels
    labels, ctab, names = nib.freesurfer.read_annot(
        str(annot_file),
        orig_ids=False,
    )

    if labels.shape[0] != vertices.shape[0]:
        raise ValueError(
            f"{hemi_name}: annotation vertex number and sphere vertex "
            f"number do not match. labels={labels.shape[0]}, "
            f"vertices={vertices.shape[0]}"
        )

    names_str = [
        name.decode("utf-8") if isinstance(name, bytes) else str(name)
        for name in names
    ]

    unique_valid_labels = np.unique(labels[labels >= 0])

    print(f"{hemi_name}: sphere vertices = {vertices.shape[0]}")
    print(f"{hemi_name}: annotation names = {len(names_str)}")
    print(f"{hemi_name}: unique labels = {len(unique_valid_labels)}")

    # -------------------------------------------------------------------------
    # Automatically exclude background and medial-wall labels
    # -------------------------------------------------------------------------

    parcel_label_indices = []
    excluded_label_indices = []

    for label_index, label_name in enumerate(names_str):

        if is_background_or_medial_wall(label_name):
            excluded_label_indices.append(label_index)
        else:
            parcel_label_indices.append(label_index)

    print(
        f"{hemi_name}: excluded labels = "
        f"{len(excluded_label_indices)}"
    )

    for label_index in excluded_label_indices:
        print(
            f"    excluded {label_index}: "
            f"{names_str[label_index]}"
        )

    print(
        f"{hemi_name}: valid parcel labels after excluding medial wall = "
        f"{len(parcel_label_indices)}"
    )

    if len(parcel_label_indices) != expected_n_parcels:

        print("\nAll annotation names:")

        for label_index, label_name in enumerate(names_str):
            print(label_index, label_name)

        raise ValueError(
            f"{hemi_name}: expected {expected_n_parcels} valid parcels, "
            f"but obtained {len(parcel_label_indices)}. "
            "Please check the annotation label structure."
        )

    # -------------------------------------------------------------------------
    # Compute the spherical centroid of each valid parcel
    # -------------------------------------------------------------------------

    centroids = np.zeros(
        (expected_n_parcels, 3),
        dtype=float,
    )

    vertex_counts = np.zeros(
        expected_n_parcels,
        dtype=int,
    )

    parcel_names = []

    for output_index, label_index in enumerate(parcel_label_indices):

        vertex_index = labels == label_index

        if not np.any(vertex_index):
            raise ValueError(
                f"{hemi_name}: parcel label index {label_index} "
                f"({names_str[label_index]}) has no vertices."
            )

        coordinates = vertices[vertex_index, :]

        # Spherical centroid calculation:
        #
        #   1. Compute the mean of all unit-sphere vertex coordinates within
        #      the parcel.
        #   2. Normalize the mean vector back to the unit sphere.
        centroid = coordinates.mean(axis=0)
        centroid_norm = np.linalg.norm(centroid)

        if centroid_norm == 0:
            raise ValueError(
                f"{hemi_name}: centroid norm is zero for parcel "
                f"{label_index} ({names_str[label_index]})."
            )

        centroid = centroid / centroid_norm

        centroids[output_index, :] = centroid
        vertex_counts[output_index] = int(vertex_index.sum())
        parcel_names.append(names_str[label_index])

    print(
        f"{hemi_name}: completed "
        f"{expected_n_parcels} parcels"
    )
    print(
        f"{hemi_name}: first parcel = "
        f"{parcel_names[0]}"
    )
    print(
        f"{hemi_name}: last parcel  = "
        f"{parcel_names[-1]}"
    )
    print(
        f"{hemi_name}: vertex count range = "
        f"{vertex_counts.min()} - {vertex_counts.max()}"
    )

    return centroids, parcel_names, vertex_counts


# =============================================================================
# 3. Compute spherical centroids for all 1000 parcels
# =============================================================================

n_parcels_total = 1000
n_parcels_hemi = 500

sphere_xyz_Schaefer1000 = np.zeros(
    (n_parcels_total, 3),
    dtype=float,
)

hemi_Schaefer1000 = np.zeros(
    (n_parcels_total, 1),
    dtype=int,
)

vertex_count_Schaefer1000 = np.zeros(
    (n_parcels_total, 1),
    dtype=int,
)

roi_names_Schaefer1000 = []

# Left hemisphere: parcels 1–500
lh_centroids, lh_names, lh_counts = compute_centroid_one_hemi(
    lh_sphere_file,
    lh_annot_file,
    n_parcels_hemi,
    "LH",
)

sphere_xyz_Schaefer1000[0:500, :] = lh_centroids
hemi_Schaefer1000[0:500, 0] = 1
vertex_count_Schaefer1000[0:500, 0] = lh_counts
roi_names_Schaefer1000.extend(lh_names)

# Right hemisphere: parcels 501–1000
rh_centroids, rh_names, rh_counts = compute_centroid_one_hemi(
    rh_sphere_file,
    rh_annot_file,
    n_parcels_hemi,
    "RH",
)

sphere_xyz_Schaefer1000[500:1000, :] = rh_centroids
hemi_Schaefer1000[500:1000, 0] = 2
vertex_count_Schaefer1000[500:1000, 0] = rh_counts
roi_names_Schaefer1000.extend(rh_names)


# =============================================================================
# 4. Quality control
# =============================================================================

norms = np.linalg.norm(
    sphere_xyz_Schaefer1000,
    axis=1,
)

print("\n========== Quality control ==========")
print(
    "sphere_xyz_Schaefer1000 shape:",
    sphere_xyz_Schaefer1000.shape,
)
print(
    "Norm range:",
    norms.min(),
    norms.max(),
)
print(
    "LH parcels:",
    int(np.sum(hemi_Schaefer1000 == 1)),
)
print(
    "RH parcels:",
    int(np.sum(hemi_Schaefer1000 == 2)),
)
print(
    "Vertex count range:",
    int(vertex_count_Schaefer1000.min()),
    int(vertex_count_Schaefer1000.max()),
)

if sphere_xyz_Schaefer1000.shape != (1000, 3):
    raise ValueError(
        "sphere_xyz_Schaefer1000 shape is not 1000 x 3."
    )

if not np.all(np.isfinite(sphere_xyz_Schaefer1000)):
    raise ValueError(
        "sphere_xyz_Schaefer1000 contains NaN or Inf."
    )

if np.max(np.abs(norms - 1)) > 1e-6:
    raise ValueError(
        "Some centroids are not unit vectors."
    )

if np.any(vertex_count_Schaefer1000 <= 0):
    raise ValueError(
        "Some parcels have zero vertices."
    )

if len(roi_names_Schaefer1000) != 1000:
    raise ValueError(
        "roi_names_Schaefer1000 does not contain 1000 names."
    )

print("Quality control passed.")


# =============================================================================
# 5. Generate the Schaefer-998 representation
# =============================================================================

# Schaefer-1000 parcel indices removed in the main analysis.
# The values follow MATLAB-style one-based indexing.
removed_roi = np.array(
    [555, 908],
    dtype=int,
).reshape(-1, 1)

# Convert the removed parcel indices to Python zero-based indexing.
removed_zero_based = removed_roi.flatten() - 1

keep_mask = np.ones(
    n_parcels_total,
    dtype=bool,
)

keep_mask[removed_zero_based] = False

# Generate retained parcel indices using MATLAB-style one-based indexing.
keep_idx998 = np.where(keep_mask)[0] + 1
keep_idx998 = keep_idx998.reshape(-1, 1)

sphere_xyz_Schaefer998 = sphere_xyz_Schaefer1000[
    keep_mask,
    :,
]

hemi_Schaefer998 = hemi_Schaefer1000[
    keep_mask,
    :,
]

vertex_count_Schaefer998 = vertex_count_Schaefer1000[
    keep_mask,
    :,
]

roi_names_Schaefer1000_array = np.array(
    roi_names_Schaefer1000,
    dtype=object,
)

roi_names_Schaefer998 = roi_names_Schaefer1000_array[
    keep_mask
]

roi_original_index998 = keep_idx998.copy()

print("\n========== Schaefer998 ==========")
print(
    "Removed ROI:",
    removed_roi.flatten(),
)
print(
    "sphere_xyz_Schaefer998 shape:",
    sphere_xyz_Schaefer998.shape,
)
print(
    "hemi_Schaefer998 shape:",
    hemi_Schaefer998.shape,
)
print(
    "Number of retained ROIs:",
    keep_idx998.shape[0],
)

if sphere_xyz_Schaefer998.shape != (998, 3):
    raise ValueError(
        "sphere_xyz_Schaefer998 shape is not 998 x 3."
    )

if hemi_Schaefer998.shape != (998, 1):
    raise ValueError(
        "hemi_Schaefer998 shape is not 998 x 1."
    )


# =============================================================================
# 6. Save the MAT file
# =============================================================================

out_mat = (
    WORK_DIR
    / "Schaefer1000_fsaverage_sphere_centroids_7Networks.mat"
)

savemat(
    out_mat,
    {
        "sphere_xyz_Schaefer1000": sphere_xyz_Schaefer1000,
        "hemi_Schaefer1000": hemi_Schaefer1000,
        "vertex_count_Schaefer1000": vertex_count_Schaefer1000,
        "sphere_xyz_Schaefer998": sphere_xyz_Schaefer998,
        "hemi_Schaefer998": hemi_Schaefer998,
        "vertex_count_Schaefer998": vertex_count_Schaefer998,
        "keep_idx998": keep_idx998,
        "removed_roi": removed_roi,
        "roi_original_index998": roi_original_index998,
        "roi_names_Schaefer1000": (
            roi_names_Schaefer1000_array.reshape(-1, 1)
        ),
        "roi_names_Schaefer998": (
            roi_names_Schaefer998.reshape(-1, 1)
        ),
    },
    do_compression=True,
)

print("\nSaved MAT file:")
print(out_mat)


# =============================================================================
# 7. Save the CSV file for manual quality inspection
# =============================================================================

df = pd.DataFrame(
    {
        "roi_index_1000": np.arange(1, 1001),
        "hemi": np.where(
            hemi_Schaefer1000.flatten() == 1,
            "LH",
            "RH",
        ),
        "x": sphere_xyz_Schaefer1000[:, 0],
        "y": sphere_xyz_Schaefer1000[:, 1],
        "z": sphere_xyz_Schaefer1000[:, 2],
        "vertex_count": (
            vertex_count_Schaefer1000.flatten()
        ),
        "keep_in_998": keep_mask,
        "roi_name": roi_names_Schaefer1000,
    }
)

out_csv = (
    WORK_DIR
    / "Schaefer1000_fsaverage_sphere_centroids_7Networks.csv"
)

df.to_csv(
    out_csv,
    index=False,
    encoding="utf-8-sig",
)

print("Saved CSV file:")
print(out_csv)


# =============================================================================
# 8. Print selected parcels for additional quality inspection
# =============================================================================

print("\n========== Key ROI check ==========")

for roi in [1, 500, 501, 555, 908, 1000]:

    index = roi - 1

    print(
        f"ROI {roi:4d} | "
        f"hemi = "
        f"{'LH' if hemi_Schaefer1000[index, 0] == 1 else 'RH'} | "
        f"name = {roi_names_Schaefer1000[index]} | "
        f"keep_in_998 = {bool(keep_mask[index])}"
    )

print("\nAll done.")
