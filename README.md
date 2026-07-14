# Propagation_rfMRI

This repository contains codes and derived data for the following manuscript:

**Intrinsic ignition-based propagation networks reveal hierarchical propagation pathways of
spontaneous activity in the human brain**

Jiangling Liu, Xi Chen, and Xuhong Liao (2026)
<!--
This repository provides the analysis codes and derived data used to investigate the propagation organization of spontaneous brain activity in resting-state functional magnetic resonance imaging (rfMRI).

Raw imaging data from the Human Connectome Project 7T dataset and the Midnight Scan Club dataset are not included in this repository.
-->
---

## Codes

The `Codes` folder contains the main MATLAB scripts used in the manuscript. The scripts are organized according to the principal analysis workflow.

Before running the scripts, users should modify the local file paths and prepare the required input data. 

---

### Folder `01_PropagationProbability`

#### `Compute_propagation_probability_matrix_REST1.m`

Detects intrinsic ignition events from regional resting-state BOLD time courses and calculates subject-level and group-level propagation probability matrices.
The construction of the propagation probability network was inspired by the intrinsic ignition framework proposed by Deco and Kringelbach <sup>1</sup>.

<!--
The main analysis steps include:
1. z-score normalization of regional BOLD time courses;
2. detection of upward-crossing ignition events at (z = 1);
3. counting target-region events within a forward temporal window of five TRs;
4. normalization by the number of ignition events in each seed region;
5. averaging propagation probability matrices across participants.
-->
Two Schaefer parcels without valid BOLD signals are excluded, resulting in 998 cortical nodes.

#### `Event_count_lag5threshold1.m`

Extracts upward-crossing ignition events from the four HCP 7T resting-state runs and calculates node-wise event counts at the individual and group levels.
The group-level event counts are subsequently used to correct regional propagation preferences for differences in ignition frequency.

---

### Folder `02_PropagationNetwork`

#### `Propagation_probability_and_characteristics.m`

Characterizes the group-level propagation probability network.
<!--
The script:

* visualizes the group-level propagation probability matrix;
* calculates the asymmetric component as (P-P^{T});
* computes the group-level resting-state functional connectivity matrix;
* assesses the relationship between propagation asymmetry and conventional functional connectivity;
* generates the corresponding visualizations.
-->

#### `Event_count_corrected_propagation_preference.m`

Calculates the regional propagation preference as the ratio between mean outgoing and mean incoming propagation probabilities.
Node-wise ignition event counts are regressed out using ordinary least-squares regression. The residualized propagation preferences are then mapped back to the Schaefer 1000-parcel space for cortical visualization.

#### `Functional_system_level_propagation.m`

Summarizes propagation probabilities at the level of functional systems.

<!--
The script:
* calculates the directed 7 × 7 system-level propagation matrix;
* compares within-system and between-system propagation probabilities;
* evaluates network connectedness across different thresholds;
* constructs the thresholded functional system-level propagation skeleton;
* performs directed and weighted modularity analysis using the Brain Connectivity Toolbox.
-->
---
### Folder `03_StepwisePropagation`

#### `compute_principal_functional_gradient.m`

Computes the principal functional gradient from group-level resting-state functional connectivity. Functional connectivity matrices are first calculated across the four HCP-7T resting-state runs and averaged across retained participants. Negative connections are removed, and the first principal component of the resulting group-level connectivity matrix is retained as the principal functional gradient.

#### `Propagation_shortest_paths_hierarchy.m`

Examines stepwise propagation steps in relation to the principal functional gradient. The primary analysis uses an absolute propagation-probability threshold of 0.20.
<!--
The script:
* evaluates weak and strong connectedness across propagation-probability thresholds;
* thresholds and binarizes the group-level propagation network;
* calculates directed shortest-path propagation steps between cortical regions;
* quantifies seed-wise associations between propagation distances and target-region gradient scores;
* generates permutation-based null distributions by shuffling target-region propagation distances.
-->
---

### Folder `04_PropagationPatterns`

#### `Propagation_pattern_clustering.m`

Identifies regional clusters with distinct stepwise propagation steps.

Candidate cluster solutions are evaluated across (k=2) to (k=10) using:

* K-means clustering;
* hierarchical clustering;
* K-medoids clustering.

The following clustering validity indices are calculated:

* Silhouette index;
* Calinski-Harabasz index;
* Davies-Bouldin index.

#### `Propagation_pattern_centroids_gradient.m`

Calculates the centroid of each propagation-profile cluster and derives the two canonical propagation patterns.

<!--
The script also:
* maps the canonical patterns from the 998-node analysis space back to the Schaefer 1000-parcel space;
* summarizes each canonical pattern at the functional system level;
* assesses its spatial relationship with the principal functional gradient.

-->

#### `Propagation_pattern1_and_pattern2_vs_gradient_spin_test.m`

Performs a spin-based spatial permutation test for the association between canonical propagation pattern 1 or 2 and the principal functional gradient.
<!--
The script:
* calculates the observed Spearman spatial correlation;
* generates hemisphere-preserving spherical rotations;
* applies one-to-one parcel reassignment using the Hungarian algorithm;
* constructs a spatial null distribution from 10,000 rotations;
* calculates spatial-autocorrelation-corrected (p_{\mathrm{spin}}) values.
-->
---

### Folder `05_Prediction`

#### `SVR_prediction_all_scores.m`

Performs prediction of cognitive and behavioral dimensions from individual propagation probability matrices.

<!--
The script:
* aligns behavioral, age, motion, and propagation data by participant ID;
* vectorizes individual propagation probability matrices;
* uses age and mean framewise displacement as covariates;
* performs ten-fold cross-validated linear support vector regression;
* conducts univariate feature selection within each training fold;
* evaluates prediction significance using 10,000 permutations;
* saves observed prediction performance, selected features, predicted scores, and null distributions.
-->

#### `SVR_10fold_Cognitive_Prediction.m`

Core function for leakage-free cross-validated support vector regression.

---

### Folder `Utilities`

#### `Schaefer1000_7_functional_system_read.m`

Reads Schaefer 1000-parcel annotation information and generates:

* functional system labels for cortical parcels;
* names of the seven functional systems;
* system-level color definitions used for visualization.

#### `make_spin_indices_parcel.m`

Generates hemisphere-preserving parcel-level spin permutation indices.

#### `random_rotation_matrix.m`

Generates random proper three-dimensional rotation matrices for spherical spin permutations.

#### `assign_rotated_points.m`

Reassigns rotated spherical coordinates to the original cortical parcels using Hungarian matching.

#### `make_Schaefer1000_sphere_centroids_windows.py`

Generates parcel-wise spherical centroids for the Schaefer2018 1000-parcel, seven-network cortical parcellation based on the fsaverage spherical surfaces and the corresponding FreeSurfer annotation files.

---

## Data

The `Data` folder contains the group-level derived data and figure source data used in the main manuscript.
Subject-level raw imaging data and behavioral data are not included.

---
### Folder `Figure1`

This folder contains the source data used to illustrate the detection of ignition events and the construction of the propagation probability matrix shown in Figure 1.

#### `Node_time_course.mat`

Example time courses used to illustrate the temporal relationship between ignition events in two cortical nodes.
<!--
This file contains the following variables:
* `One_node_time_course`: example time course of one cortical node;
* `Other_node_time_course`: example time course of another cortical node.
These time courses are used to illustrate how an ignition event in one node may be followed by an ignition event in another node within the predefined temporal window in Figure 1.
-->
#### `Schematic_propagation_probability_matrix.mat`

Randomly generated propagation probability matrix used as a schematic illustration of the directed propagation probability matrix in Figure 1.
<!--
This file contains the following variable:
* `Schematic_propagation_probability_matrix`: a randomly generated illustrative matrix in which each element represents a hypothetical propagation probability from a seed node to a target node.
This matrix is provided solely for conceptual visualization and does not contain empirical data from the HCP, MSC, or any individual participant.
-->
---

### Folder `Figure2`

This folder contains the source data for the characterization of the group-level propagation probability network shown in Figure 2.

#### `Propagation_probability_matrix_and_asymmetry_and_functional_connectivity.mat`

Group-level propagation probability matrix, its asymmetric component, and the corresponding functional connectivity matrix.
<!--
This file contains the following variables:
* `Propagation_probability_matrix`: group-level directed propagation probability matrix;
* `Propagation_probability_asymmetry_matrix`: asymmetric component of the propagation probability matrix, calculated as the elementwise difference between the propagation probability matrix and its transpose;
* `Functional_connectivity_group_mean`: group-mean resting-state functional connectivity matrix.
These data are used to display the group-level propagation probability network in Figure 2A and to assess the relationship between propagation asymmetry and conventional functional connectivity in Figure 2B.
-->

#### `Propagation_preference.mat`

Regional propagation preferences after correction for regional intrinsic ignition event counts.

#### `Propagation_probability_within_and_between_system_mean.mat`

Mean within-system and between-system propagation probabilities for the seven cortical functional systems.

<!--
This file contains the following variables:
* `Propagation_probability_within_system_mean`: mean within-system propagation probability for each functional system;
* `Propagation_probability_between_system_mean`: mean between-system propagation probability for each functional system.
These data are used to compare within-system and between-system propagation probabilities in Figure 2D.
-->

#### `Propagation_skeleton.mat`

Thresholded functional system-level propagation skeleton.
<!--
This file contains the following variable:
* `Propagation_skeleton`: a directed 7 × 7 functional system-level propagation matrix retained after thresholding.
These data are used to display the modular organization of the functional system-level propagation skeleton in Figure 2E.
-->
---

### Folder `Figure3`

This folder contains the source data for the analyses of stepwise propagation steps and their relationships with the principal functional gradient shown in Figure 3.

#### `Stepwise_propagation_steps.mat`

Interregional stepwise propagation-step matrix derived from the thresholded group-level propagation probability network.
<!--
This file contains the following variable:
* `Stepwise_propagation_steps`: an interregional matrix in which each element represents the minimum number of propagation steps between a seed region and a target region.
These data are used to display the interregional stepwise propagation matrix in Figure 3A and serve as the basis for the subsequent seed-wise analyses.
-->

#### `Relation_to_FCG_and_nullmode.mat`

Observed and null-model associations between seed-wise propagation distances and the principal functional gradient.
<!--
This file contains the following variables:
* `Relation_to_functional_data`: observed seed-wise correlations between propagation steps and the principal functional gradient scores of the corresponding target regions;
* `Relation_to_functional_nullmode_data`: null distributions of the propagation-gradient correlations generated by permutation testing.
These data are used to display the seed-wise distribution and permutation-based null distribution of propagation-gradient correlations in Figures 3B and 3C.
-->

#### `Relation_to_functional_separation_data.mat`

Seed-wise associations between propagation steps and functional hierarchical separation along the principal functional gradient.

#### `One_representative_stepwise_propagation_steps_and_gradient_different.mat`

Propagation distances and principal functional gradient differences for the representative seed region displayed in Figure 3E.

<!--
This file contains the following variables:
* `one_representative_stepwise_propagation_steps`: propagation steps from the representative seed region to all target regions;
* `one_representative_gradient_difference`: absolute differences in principal functional gradient scores between the representative seed region and all target regions.
These data are used to display the relationship between propagation distance and gradient difference for the representative seed region in Figure 3E.
-->

---

### Folder `Figure4`

This folder contains the source data for the clustering of regional stepwise propagation profiles, the reordered stepwise propagation step matrix, and the two canonical propagation patterns shown in Figure 4.

#### `Cluster_number_selection.mat`

Clustering validity measures used to determine the optimal number of propagation-profile clusters.
<!--
Three clustering methods were evaluated:
* K-means clustering;
* hierarchical clustering;
* K-medoids clustering.

For each clustering method, three validity indices were calculated across the evaluated candidate cluster numbers:
* Silhouette index;
* Calinski-Harabasz index;
* Davies-Bouldin index.
This file contains the following variables:
* `sil_kmeans`: Silhouette indices obtained using K-means clustering;
* `ch_kmeans`: Calinski-Harabasz indices obtained using K-means clustering;
* `db_kmeans`: Davies-Bouldin indices obtained using K-means clustering;
* `sil_hier`: Silhouette indices obtained using hierarchical clustering;
* `ch_hier`: Calinski-Harabasz indices obtained using hierarchical clustering;
* `db_hier`: Davies-Bouldin indices obtained using hierarchical clustering;
* `sil_med`: Silhouette indices obtained using K-medoids clustering;
* `ch_med`: Calinski-Harabasz indices obtained using K-medoids clustering;
* `db_med`: Davies-Bouldin indices obtained using K-medoids clustering.
These data are used to evaluate the optimal number of clusters displayed in Figure 4A.
-->

#### `Cluster_assignment_label_Schaefer1000.mat`

Cluster assignment of each cortical region based on its stepwise propagation profile.

<!--
This file contains the following variable:
* `Cluster_assignment_label_Schaefer1000`: cluster-assignment label for each cortical region in the Schaefer 1000-parcel framework.
These labels are used to display the spatial distribution of the two propagation-profile clusters and to reorder the interregional propagation-step matrix in Figure 4A.
-->

#### `Reordered_stepwise_propagation_steps_matrix.mat`

Interregional stepwise propagation matrix reordered according to the regional cluster assignments.

<!--
This file contains the following variable:
* `Reordered_stepwise_propagation_step`: reordered interregional propagation-step matrix.
These data are used to display the cluster-organized propagation-step matrix in Figure 4A.
-->

#### `Canonical_propagation_pattern_1and2_Schaefer1000.mat`

Regional representations of the two canonical propagation patterns.

<!--
This file contains the following variables:
* `Canonical_propagation_pattern_1_schaefer1000`: canonical propagation pattern derived from the centroid of cluster 1;
* `Canonical_propagation_pattern_2_schaefer1000`: canonical propagation pattern derived from the centroid of cluster 2.
These data are used to display the regional and functional system-level distributions of canonical propagation patterns 1 and 2 in Figures 4B and 4C, respectively.
-->

#### `Principal_functional_gradient.mat`

Principal functional gradient derived from the group-level functional connectivity matrix.

<!--
This file contains the following variable:
* `Principal_functional_gradient`: principal functional gradient score for each cortical region.
These data are used to assess the spatial relationships between the two canonical propagation patterns and the principal functional gradient in Figures 4B and 4C.
-->
---

### Folder `Figure5`

This folder contains the source data for the prediction of cognitive and tobacco-use scores and the spatial distributions of the corresponding prediction weights.

#### `Cognitive_predict_score.mat`

Actual and predicted cognitive scores obtained using support vector regression with ten-fold cross-validation.

<!--
This file contains the following variables:
* `Actual_cognitive_score`: actual cognitive scores;
* `Predicted_cognitive_score`: cognitive scores predicted from individual propagation probability matrices.
These data are used to display the cognitive prediction performance in Figure 5A.
-->

#### `Cognitive_predict_weight_Schaefer1000.mat`

Regional distribution of predictive weights for cognitive-score prediction based on the Schaefer 1000-parcel cortical parcellation.

<!--
This file contains the following variable:
* `Cognitive_predict_weight_Schaefer1000`: regional predictive weights summarized from the trained linear support vector regression models.
These data are used to visualize the spatial distribution of cognitive prediction weights in Figure 5A.
-->

#### `System_level_weights_of_cognitive_predict.mat`

Functional system-level distribution of predictive weights for cognitive-score prediction.
<!--
This file contains the following variable:
* `System_level_weights_of_cognitive_predict`: a 7 × 7 matrix representing predictive weights between the seven cortical functional systems.
These data are used to display the system-level distribution of cognitive prediction weights in Figure 5A.
-->

#### `Tobacco_use_predict_score.mat`

Actual and predicted tobacco-use scores obtained using support vector regression with ten-fold cross-validation.

<!--
This file contains the following variables:
* `Actual_tobacco_use_score`: actual tobacco-use scores;
* `Predicted_tobacco_use_score`: tobacco-use scores predicted from individual propagation probability matrices.
These data are used to display the tobacco-use prediction performance in Figure 5B.
-->
#### `Tobacco_use_predict_weight_Schaefer1000.mat`

Regional distribution of predictive weights for tobacco-use scores prediction based on the Schaefer 1000-parcel cortical parcellation.
<!--
This file contains the following variable:
* `Tobacco_use_predict_weight_Schaefer1000`: regional predictive weights summarized from the trained linear support vector regression models.
These data are used to visualize the spatial distribution of tobacco-use prediction weights in Figure 5B.
-->

#### `System_level_weights_of_tobacco_use_predict.mat`

Functional system-level distribution of predictive weights for tobacco-use scores prediction.
<!--
This file contains the following variable:
* `System_level_weights_of_tobacco_use_predict`: a 7 × 7 matrix representing predictive weights between the seven cortical functional systems.
These data are used to display the system-level distribution of tobacco-use prediction weights in Figure 5B.
-->
---

## Datasets

The neuroimaging data used in this study were obtained from two publicly available resting-state fMRI datasets.

### Human Connectome Project 7T Dataset

The Human Connectome Project Young Adult S1200 release was used as the discovery dataset <sup>2,3</sup>. Information about the dataset and data-access procedures is available from the following official websites:

* [HCP Young Adult Data Releases](https://www.humanconnectome.org/study/hcp-young-adult/data-releases)
* [HCP S1200 Data Release](https://www.humanconnectome.org/study/hcp-young-adult/document/1200-subjects-data-release)

### Midnight Scan Club Dataset

The Midnight Scan Club dataset was used as an independent validation dataset <sup>4</sup>. The dataset is available from OpenNeuro:

* [Midnight Scan Club dataset: OpenNeuro ds000224](https://openneuro.org/datasets/ds000224)

Raw and subject-level neuroimaging data are not included in this repository. Users should obtain the original data from the corresponding official repositories and comply with their respective data-use requirements.

---

## Parcellations

### Folder `Parcellations`

This folder contains the Schaefer cortical parcellations at 200-, 400-, and 1000-parcel resolutions with the corresponding Yeo seven-network annotations <sup>5,6</sup>.

---

## Software Requirements

The main analyses were implemented in MATLAB, while Python was used to generate parcel-wise spherical centroids for the Schaefer-1000 parcellation.

The following software, toolboxes, and packages are required for specific analyses:

* MATLAB;
* Statistics and Machine Learning Toolbox for MATLAB;
* Brain Connectivity Toolbox for graph-theoretical and directed modularity analyses <sup>7</sup>;
* Optimization Toolbox for one-to-one Hungarian parcel reassignment in the spin-based spatial permutation tests <sup>8</sup>;
* BrainNet Viewer for cortical surface visualization <sup>9</sup>;
*
* Python;
* NumPy for numerical array operations and spherical-coordinate processing <sup>10</sup>;
* pandas for organizing and exporting parcel-wise spherical centroid information <sup>11</sup>;
* NiBabel for reading fsaverage spherical surfaces and FreeSurfer annotation files <sup>12</sup>;
* SciPy for exporting the generated spherical centroid information to MATLAB MAT files <sup>13</sup>.

Python was used to generate the Schaefer-1000 parcel-wise spherical centroids from the fsaverage spherical surfaces and corresponding FreeSurfer annotation files.

The final spin-based spatial permutation tests were implemented using custom MATLAB functions. The Python script prepares the parcel-wise spherical coordinates and hemisphere labels but does not perform the final spin-test calculation.

Detailed software versions and local path configurations should be adjusted according to the user's computing environment.

---

---

## References

1. G. Deco, M. L. Kringelbach, Hierarchy of information processing in the brain: A novel “intrinsic ignition” framework. *Neuron* 94, 961-968 (2017).

2. K. Uğurbil et al., Pushing spatial and temporal resolution for functional and diffusion MRI in the Human Connectome Project. *NeuroImage* 80, 80-104 (2013).

3. D. C. Van Essen et al., The WU-Minn Human Connectome Project: An overview. *NeuroImage* 80, 62-79 (2013).

4. E. M. Gordon et al., Precision functional mapping of individual human brains. *Neuron* 95, 791-807.e7 (2017).

5. A. Schaefer et al., Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI. *Cereb. Cortex* 28, 3095-3114 (2018).

6. B. T. Yeo et al., The organization of the human cerebral cortex estimated by intrinsic functional connectivity. *J. Neurophysiol.* 106, 1125-1165 (2011).

7. M. Rubinov, O. Sporns, Complex network measures of brain connectivity: Uses and interpretations. *NeuroImage* 52, 1059-1069 (2010).

8. H. W. Kuhn, The Hungarian method for the assignment problem. *Nav. Res. Logist. Q.* 2, 83-97 (1955).

9. M. Xia, J. Wang, Y. He, BrainNet Viewer: A network visualization tool for human brain connectomics. *PLoS One* 8, e68910 (2013).

10. C. R. Harris et al., Array programming with NumPy. *Nature* 585, 357-362 (2020).

11. W. McKinney, Data structures for statistical computing in Python. *Proc. 9th Python Sci. Conf.*, 56-61 (2010).

12. M. Brett et al., nipy/nibabel: Python software for accessing neuroimaging file formats. Zenodo, doi: 10.5281/zenodo.591597 (2022).

13. P. Virtanen et al., SciPy 1.0: Fundamental algorithms for scientific computing in Python. *Nat. Methods* 17, 261-272 (2020).

---

## Contact

**Xuhong Liao, Ph.D.**

School of Systems Science,

Beijing Key Laboratory of Brain Imaging and Connectomics,

Beijing Normal University, Beijing, China

Email: [liaoxuhong@bnu.edu.cn](mailto:liaoxuhong@bnu.edu.cn)
