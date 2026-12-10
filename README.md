# Code and analysis workflow for: Cationic nanocarriers are pharmacologically active immunomodulators that potentiate anti-PD-1 therapy in breast cancer

This repository contains the analysis code for the single-cell RNA-seq (scRNA-seq) and spatial transcriptomics (Visium) analyses in the manuscript. It does not contain raw sequencing data or large processed matrices; these are available from GEO (GSE333771 and GSE334261) and can be downloaded using the instructions below.

Contact: Tianyu Li (lity@ipe.ac.cn) and Kam W. Leong (kam.leong@columbia.edu)

# System requirements
- Python 3.9+ (Scanpy, scVelo, Cell2location, scikit-learn, statsmodels)
- R 4.1.0 (Seurat v4.3.0, sctransform v2, clusterProfiler)
- Cell Ranger v6.1.2; Space Ranger v2.0.1
- Memory: >= 64 GB recommended for scRNA-seq and spatial integration

# Data availability and inputs
Raw FASTQ and large matrices are not hosted on GitHub due to size. Processed data are available at GEO:
- scRNA-seq: GSE333771
- Spatial transcriptomics: GSE334261

After download, place files as follows:
- data/scRNAseq/filtered_feature_bc_matrix.h5
- data/spatial/<sample>/outs/filtered_feature_bc_matrix.h5
- data/spatial/<sample>/outs/spatial/
- data/metadata/sample_metadata.csv

# Repository structure
README.md
LICENSE
config/config.example.yaml
environment/
data/README_data.md
scripts/scRNAseq/
scripts/spatial/
results/tables/
docs/

# Workflow overview: scRNA-seq
Input: Cell Ranger filtered feature-barcode matrix (GSE333771).

Steps:
1. Cell Ranger v6.1.2 alignment to mm10 (GENCODE VM23).
2. QC and filtering in Scanpy v1.9.3: cells with <500 genes or >15% mitochondrial reads excluded.
3. Normalization, highly variable genes, PCA, neighbors, Leiden clustering, UMAP.
4. Cell-type annotation using canonical markers (Epcam, Pecam1, Pdgfrb, Cd68, Cd3d, Ms4a1, Jchain, Mki67).
5. Differential expression: two-sided Wilcoxon rank-sum test, BH correction, |log2FC| >= 0.25, FDR < 0.05, within each cluster/comparison.
6. RNA velocity: Velocyto v0.17.16 and scVelo v0.2.1 (dynamical mode).
7. KEGG ORA: clusterProfiler, BH correction, KEGG REST API accessed YYYY-MM-DD, organism = mmu.
8. Figure generation.

Outputs:
- results/figures/Fig3B-E, Fig4A-B/E-F, Fig5A/C-D/F-H, FigS3-S4

# Workflow overview: spatial transcriptomics
Input: Space Ranger v2.0.1 output (filtered_feature_bc_matrix.h5, spatial folder, scalefactors_json.json).

Steps:
1. Space Ranger alignment to mm10-2020-A.
2. Loading and SCTransform normalization in Seurat v4.3.0 with sctransform v2.
3. Graph-based clustering and neighborhood annotation using marker genes.
4. Cell2location deconvolution using matched scRNA-seq reference (N_cells_per_location = <X>, detection_alpha = <X>, max_epochs = 30000).
5. NMF co-localization analysis and permutation testing: co-localization statistic N_ab/(T_a+T_b), row normalization, binarization threshold 0.1, 1,000 independent column permutations, BH correction; sensitivity at 0.05 and 0.2.
6. Spatial feature plots (`SpatialFeaturePlot`, pt.size.factor = 2.5).

Outputs:
- results/figures/Fig3F, Fig4C-D/G, Fig5E, FigS4A, FigS5D/F
