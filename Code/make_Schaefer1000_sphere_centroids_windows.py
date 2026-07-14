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
#   The local WORK_DIR path must be modified before running the script.
# =============================================================================

"""
make_Schaefer1000_sphere_centroids_windows.py

功能：
基于 fsaverage sphere surface 和 Schaefer2018 1000 parcels 7 networks annotation，
计算每个 parcel 的 spherical centroid。

输入文件：
1. fsaverage/surf/lh.sphere
2. fsaverage/surf/rh.sphere
3. label/lh.Schaefer2018_1000Parcels_7Networks_order.annot
4. label/rh.Schaefer2018_1000Parcels_7Networks_order.annot

输出文件：
1. Schaefer1000_fsaverage_sphere_centroids_7Networks.mat
2. Schaefer1000_fsaverage_sphere_centroids_7Networks.csv

核心输出变量：
- sphere_xyz_Schaefer1000 : 1000 x 3
- hemi_Schaefer1000       : 1000 x 1, 1 = LH, 2 = RH

- sphere_xyz_Schaefer998  : 998 x 3
- hemi_Schaefer998        : 998 x 1
- keep_idx998             : 去除 ROI 555 和 908 后保留的原始 Schaefer1000 ROI 编号
- removed_roi             : [555; 908]

说明：
Schaefer annotation 中通常包含：
    Background+FreeSurfer_Defined_Medial_Wall
因此每个半球 annotation names 会显示 501 个标签。
本代码会自动排除 background / medial wall，只保留 500 个真实 parcel。
"""

from pathlib import Path

import numpy as np
import pandas as pd
import nibabel as nib
from scipy.io import savemat


# ============================================================
# 1. 设置路径
# ============================================================

WORK_DIR = Path(
    r"D:\learn\phd_research\Code\network_dynamic\Intrinsic_Ignition"
    r"\Figure_and_Data_PNAS_Matu\Schaefer1000_spin_files"
)

lh_sphere_file = WORK_DIR / "fsaverage" / "surf" / "lh.sphere"
rh_sphere_file = WORK_DIR / "fsaverage" / "surf" / "rh.sphere"

lh_annot_file = WORK_DIR / "label" / "lh.Schaefer2018_1000Parcels_7Networks_order.annot"
rh_annot_file = WORK_DIR / "label" / "rh.Schaefer2018_1000Parcels_7Networks_order.annot"

required_files = [
    lh_sphere_file,
    rh_sphere_file,
    lh_annot_file,
    rh_annot_file,
]

for f in required_files:
    if not f.exists():
        raise FileNotFoundError(f"Cannot find file: {f}")

print("All required input files exist.")
print("WORK_DIR:", WORK_DIR)


# ============================================================
# 2. 工具函数
# ============================================================

def normalize_rows(x):
    """
    将每一行三维坐标归一化为单位向量。

    Parameters
    ----------
    x : ndarray, shape = n x 3

    Returns
    -------
    x_norm : ndarray, shape = n x 3
    """

    norm = np.linalg.norm(x, axis=1, keepdims=True)

    if np.any(norm == 0):
        raise ValueError("Zero-length vector found during row normalization.")

    return x / norm


def is_background_or_medial_wall(name):
    """
    判断 annotation label name 是否为 background / medial wall / unknown。

    Schaefer annotation 中常见：
    Background+FreeSurfer_Defined_Medial_Wall
    这个标签不是有效 parcel，必须排除。
    """

    name_lower = name.lower()

    keywords = [
        "background",
        "medial",
        "wall",
        "unknown",
        "???",
    ]

    return any(k in name_lower for k in keywords)


def compute_centroid_one_hemi(sphere_file, annot_file, expected_n_parcels, hemi_name):
    """
    对单个半球计算 Schaefer parcel 的 spherical centroid。

    Parameters
    ----------
    sphere_file : Path
        lh.sphere 或 rh.sphere。

    annot_file : Path
        lh/rh.Schaefer2018_1000Parcels_7Networks_order.annot。

    expected_n_parcels : int
        Schaefer1000 每个半球应该为 500 个 parcel。

    hemi_name : str
        'LH' 或 'RH'。

    Returns
    -------
    centroids : ndarray, shape = 500 x 3
        每个 parcel 的 spherical centroid。

    parcel_names : list[str]
        每个 parcel 的名称，不包含 background / medial wall。

    vertex_counts : ndarray, shape = 500
        每个 parcel 包含的 surface vertices 数量。
    """

    print(f"\nProcessing {hemi_name} hemisphere")

    # -------------------------
    # 读取 sphere surface
    # -------------------------
    vertices, faces = nib.freesurfer.read_geometry(str(sphere_file))
    vertices = vertices.astype(float)

    # FreeSurfer sphere 坐标通常半径约为 100。
    # spin test 只需要方向，因此这里归一化到单位球面。
    vertices = normalize_rows(vertices)

    # -------------------------
    # 读取 annotation
    # -------------------------
    # orig_ids=False 时，labels 通常映射到 names 的索引：
    # 0 可能是 Background+FreeSurfer_Defined_Medial_Wall
    # 1-500 是真正的 Schaefer parcel
    labels, ctab, names = nib.freesurfer.read_annot(str(annot_file), orig_ids=False)

    if labels.shape[0] != vertices.shape[0]:
        raise ValueError(
            f"{hemi_name}: annotation vertex number and sphere vertex number do not match. "
            f"labels={labels.shape[0]}, vertices={vertices.shape[0]}"
        )

    names_str = [
        n.decode("utf-8") if isinstance(n, bytes) else str(n)
        for n in names
    ]

    unique_valid_labels = np.unique(labels[labels >= 0])

    print(f"{hemi_name}: sphere vertices = {vertices.shape[0]}")
    print(f"{hemi_name}: annotation names = {len(names_str)}")
    print(f"{hemi_name}: unique labels = {len(unique_valid_labels)}")

    # -------------------------
    # 自动排除 background / medial wall
    # -------------------------
    parcel_label_indices = []
    excluded_label_indices = []

    for idx, name in enumerate(names_str):
        if is_background_or_medial_wall(name):
            excluded_label_indices.append(idx)
        else:
            parcel_label_indices.append(idx)

    print(f"{hemi_name}: excluded labels = {len(excluded_label_indices)}")
    for idx in excluded_label_indices:
        print(f"    excluded {idx}: {names_str[idx]}")

    print(
        f"{hemi_name}: valid parcel labels after excluding medial wall = "
        f"{len(parcel_label_indices)}"
    )

    if len(parcel_label_indices) != expected_n_parcels:
        print("\nAll annotation names:")
        for i, n in enumerate(names_str):
            print(i, n)

        raise ValueError(
            f"{hemi_name}: expected {expected_n_parcels} valid parcels, "
            f"but got {len(parcel_label_indices)}. "
            "Please check annotation label structure."
        )

    # -------------------------
    # 计算每个真实 parcel 的 spherical centroid
    # -------------------------
    centroids = np.zeros((expected_n_parcels, 3), dtype=float)
    vertex_counts = np.zeros(expected_n_parcels, dtype=int)
    parcel_names = []

    for out_idx, label_idx in enumerate(parcel_label_indices):

        vertex_idx = labels == label_idx

        if not np.any(vertex_idx):
            raise ValueError(
                f"{hemi_name}: parcel label index {label_idx} "
                f"({names_str[label_idx]}) has no vertices."
            )

        coords = vertices[vertex_idx, :]

        # spherical centroid：
        # 1. 对 parcel 内所有单位球面顶点坐标求均值；
        # 2. 将均值向量重新归一化到单位球面。
        centroid = coords.mean(axis=0)
        centroid_norm = np.linalg.norm(centroid)

        if centroid_norm == 0:
            raise ValueError(
                f"{hemi_name}: centroid norm is zero for parcel "
                f"{label_idx} ({names_str[label_idx]})."
            )

        centroid = centroid / centroid_norm

        centroids[out_idx, :] = centroid
        vertex_counts[out_idx] = int(vertex_idx.sum())
        parcel_names.append(names_str[label_idx])

    print(f"{hemi_name}: completed {expected_n_parcels} parcels")
    print(f"{hemi_name}: first parcel = {parcel_names[0]}")
    print(f"{hemi_name}: last parcel  = {parcel_names[-1]}")
    print(f"{hemi_name}: vertex count range = {vertex_counts.min()} - {vertex_counts.max()}")

    return centroids, parcel_names, vertex_counts


# ============================================================
# 3. 计算左右半球 1000 个 parcel centroid
# ============================================================

n_parcels_total = 1000
n_parcels_hemi = 500

sphere_xyz_Schaefer1000 = np.zeros((n_parcels_total, 3), dtype=float)
hemi_Schaefer1000 = np.zeros((n_parcels_total, 1), dtype=int)
vertex_count_Schaefer1000 = np.zeros((n_parcels_total, 1), dtype=int)
roi_names_Schaefer1000 = []

# 左半球：ROI 1-500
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

# 右半球：ROI 501-1000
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


# ============================================================
# 4. 质量检查
# ============================================================

norms = np.linalg.norm(sphere_xyz_Schaefer1000, axis=1)

print("\n========== Quality control ==========")
print("sphere_xyz_Schaefer1000 shape:", sphere_xyz_Schaefer1000.shape)
print("Norm range:", norms.min(), norms.max())
print("LH parcels:", int(np.sum(hemi_Schaefer1000 == 1)))
print("RH parcels:", int(np.sum(hemi_Schaefer1000 == 2)))
print(
    "Vertex count range:",
    int(vertex_count_Schaefer1000.min()),
    int(vertex_count_Schaefer1000.max()),
)

if sphere_xyz_Schaefer1000.shape != (1000, 3):
    raise ValueError("sphere_xyz_Schaefer1000 shape is not 1000 x 3.")

if not np.all(np.isfinite(sphere_xyz_Schaefer1000)):
    raise ValueError("sphere_xyz_Schaefer1000 contains NaN or Inf.")

if np.max(np.abs(norms - 1)) > 1e-6:
    raise ValueError("Some centroids are not unit vectors.")

if np.any(vertex_count_Schaefer1000 <= 0):
    raise ValueError("Some parcels have zero vertices.")

if len(roi_names_Schaefer1000) != 1000:
    raise ValueError("roi_names_Schaefer1000 does not contain 1000 names.")

print("Quality control passed.")


# ============================================================
# 5. 生成 Schaefer998
# ============================================================

# 你主分析中去除的两个 Schaefer1000 ROI，MATLAB 风格编号
removed_roi = np.array([555, 908], dtype=int).reshape(-1, 1)

# 转为 Python 0-based index
removed_zero_based = removed_roi.flatten() - 1

keep_mask = np.ones(n_parcels_total, dtype=bool)
keep_mask[removed_zero_based] = False

# MATLAB 风格 1-based index
keep_idx998 = np.where(keep_mask)[0] + 1
keep_idx998 = keep_idx998.reshape(-1, 1)

sphere_xyz_Schaefer998 = sphere_xyz_Schaefer1000[keep_mask, :]
hemi_Schaefer998 = hemi_Schaefer1000[keep_mask, :]
vertex_count_Schaefer998 = vertex_count_Schaefer1000[keep_mask, :]

roi_names_Schaefer1000_array = np.array(roi_names_Schaefer1000, dtype=object)
roi_names_Schaefer998 = roi_names_Schaefer1000_array[keep_mask]
roi_original_index998 = keep_idx998.copy()

print("\n========== Schaefer998 ==========")
print("Removed ROI:", removed_roi.flatten())
print("sphere_xyz_Schaefer998 shape:", sphere_xyz_Schaefer998.shape)
print("hemi_Schaefer998 shape:", hemi_Schaefer998.shape)
print("Number of retained ROIs:", keep_idx998.shape[0])

if sphere_xyz_Schaefer998.shape != (998, 3):
    raise ValueError("sphere_xyz_Schaefer998 shape is not 998 x 3.")

if hemi_Schaefer998.shape != (998, 1):
    raise ValueError("hemi_Schaefer998 shape is not 998 x 1.")


# ============================================================
# 6. 保存 MAT 文件
# ============================================================

out_mat = WORK_DIR / "Schaefer1000_fsaverage_sphere_centroids_7Networks.mat"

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
        "roi_names_Schaefer1000": roi_names_Schaefer1000_array.reshape(-1, 1),
        "roi_names_Schaefer998": roi_names_Schaefer998.reshape(-1, 1),
    },
    do_compression=True,
)

print("\nSaved MAT file:")
print(out_mat)


# ============================================================
# 7. 保存 CSV 文件，便于人工检查
# ============================================================

df = pd.DataFrame(
    {
        "roi_index_1000": np.arange(1, 1001),
        "hemi": np.where(hemi_Schaefer1000.flatten() == 1, "LH", "RH"),
        "x": sphere_xyz_Schaefer1000[:, 0],
        "y": sphere_xyz_Schaefer1000[:, 1],
        "z": sphere_xyz_Schaefer1000[:, 2],
        "vertex_count": vertex_count_Schaefer1000.flatten(),
        "keep_in_998": keep_mask,
        "roi_name": roi_names_Schaefer1000,
    }
)

out_csv = WORK_DIR / "Schaefer1000_fsaverage_sphere_centroids_7Networks.csv"
df.to_csv(out_csv, index=False, encoding="utf-8-sig")

print("Saved CSV file:")
print(out_csv)


# ============================================================
# 8. 额外打印几个关键 ROI，方便检查
# ============================================================

print("\n========== Key ROI check ==========")
for roi in [1, 500, 501, 555, 908, 1000]:
    idx = roi - 1
    print(
        f"ROI {roi:4d} | "
        f"hemi = {'LH' if hemi_Schaefer1000[idx, 0] == 1 else 'RH'} | "
        f"name = {roi_names_Schaefer1000[idx]} | "
        f"keep_in_998 = {bool(keep_mask[idx])}"
    )

print("\nAll done.")