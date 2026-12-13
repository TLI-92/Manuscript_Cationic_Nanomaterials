# 01_qc_clustering.R
# Description: Load Space Ranger output, perform quality control, normalization (SCTransform), and clustering.

library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
library(magrittr)
source("utils.R") # Load the custom SaveImage function

# --- 1. Configuration ---
sample_name <- "TL01" # Change this to loop over all samples if needed
data_dir <- file.path("../data/spatial", sample_name) # Relative path to GitHub repo
output_dir <- file.path("../results/spatial", sample_name)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# --- 2. Load Data ---
cat("Loading spatial data for:", sample_name, "\n")
samp <- Load10X_Spatial(data.dir = data_dir)
samp@meta.data %<>% mutate(UMIs = nCount_Spatial, Genes = nFeature_Spatial)

# --- 3. Quality Control ---
samp <- subset(samp, subset = Genes > 20)
samp[["percent.mt"]] <- PercentageFeatureSet(samp, pattern = "^mt-")

# Remove Gm and Rp genes
counts <- GetAssayData(samp, assay = "Spatial")
counts <- counts[-grep(pattern = "^Gm|^Rp", x = rownames(counts)), ]
samp <- subset(samp, features = rownames(counts))

# Filter spots by mitochondrial percentage
samp <- subset(samp, subset = percent.mt < 20)

# --- 4. Normalization & Clustering ---
# SCTransform (Seurat v5 recommends doing this after filtering)
samp <- SCTransform(samp, assay = "Spatial", verbose = FALSE, return.only.var.genes = FALSE)
samp@meta.data %<>% mutate(UMIs_SCT = nCount_SCT, Genes_SCT = nFeature_SCT)

# Dimensional Reduction
samp <- RunPCA(samp, assay = "SCT", verbose = FALSE)
samp <- FindNeighbors(samp, reduction = "pca", dims = 1:30)
samp <- FindClusters(samp, verbose = FALSE, resolution = 0.7)
samp <- RunUMAP(samp, reduction = "pca", dims = 1:30)

# Save intermediate RDS
saveRDS(samp, file = file.path(output_dir, "samp_clustered.rds"))