# 02_annotation.R
# Description: Assign cell types to clusters, visualize spatial distribution, and export marker genes.

library(Seurat)
library(ggplot2)
library(dplyr)
source("utils.R")

sample_name <- "TL01"
output_dir <- file.path("../results/spatial", sample_name)
samp <- readRDS(file.path(output_dir, "samp_clustered.rds"))

# --- 1. Rename Clusters ---
# Based on your original code mapping
new_cluster_ids <- c(
  "0" = "Necrosis", "1" = "Cancer", "2" = "Cancer", "3" = "Macrophage", 
  "4" = "Neutrophil", "5" = "Fibroblast", "6" = "Cancer:Proliferating", 
  "7" = "Neutrophil", "8" = "Fibroblast", "9" = "Macrophage", 
  "10" = "Fibroblast", "11" = "Keratinocyte", "12" = "Cancer:Proliferating", 
  "13" = "Keratinocyte"
)
# Note: Your original code had mismatched lengths. Adjust this mapping if you have more clusters (e.g., up to 18).
samp <- RenameIdents(samp, new_cluster_ids)

# Set factor levels for consistent plotting order
my_levels <- c("Necrosis", "Cancer", "Cancer:Proliferating", "Fibroblast", 
               "Endothelial", "Macrophage", "Neutrophil", "T", "Keratinocyte")
samp@active.ident <- factor(samp@active.ident, levels = intersect(my_levels, levels(samp@active.ident)))

# --- 2. Visualization ---
p_umap <- DimPlot(samp, reduction = "umap", label = TRUE, pt.size = 0.8)
SaveImage("UMAP_annotated", output_dir, width = 8, height = 6)

p_spatial <- SpatialDimPlot(samp, label.size = 3, pt.size = 2.0, stroke = 0) &
  scale_x_continuous(name = "X", expand = expansion(mult = c(0.008, 0.008))) &
  scale_y_continuous(name = "Y", expand = expansion(mult = c(0.008, 0.008))) &
  theme(legend.position = "right")
SaveImage("Spatial_annotated", output_dir, width = 10, height = 8)

# --- 3. Find Marker Genes ---
# Find all markers for the new cell types
samp.markers <- FindAllMarkers(samp, logfc.threshold = 0.25, min.pct = 0.1, only.pos = FALSE)
write.csv(samp.markers, file = file.path(output_dir, "AllMarkers.csv"), row.names = FALSE)

# Export Top 10 markers per cluster
top10 <- samp.markers %>% 
  group_by(cluster) %>% 
  filter(p_val_adj < 1e-5) %>% 
  top_n(wt = abs(avg_log2FC), n = 10)
write.csv(top10, file = file.path(output_dir, "Top10_Markers.csv"), row.names = FALSE)

# Save final annotated object
saveRDS(samp, file = file.path(output_dir, "samp_annotated.rds"))