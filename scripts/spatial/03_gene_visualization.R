# 03_gene_visualization.R
# Description: Visualize spatial expression of specific gene sets, spatially variable genes, and cell cycle scoring.

library(Seurat)
library(ggplot2)
library(scCustomize)
source("utils.R")

sample_name <- "TL01"
output_dir <- file.path("../results/spatial", sample_name)
samp <- readRDS(file.path(output_dir, "samp_annotated.rds"))

# --- 1. Define Gene Sets for Visualization ---
gene_sets <- list(
  Immune = c('Cd14', 'Prf1', 'Ptprc', 'Itgam', 'Cd86', 'Il6ra', 'Il6st'),
  TLR_Pathway = c('Tlr3', 'Tlr2', 'Tlr4', "Tlr9", 'Cd8a', 'Cd8b1', 'Il1b', 'Myd88', "Nfkb2"),
  Proliferation = c('Pcna', 'Apex1', 'Bub3', "Tk1", 'Mki67', 'Dnmt1', "Dtymk", "Aurka"),
  EMT_Metastasis = c('Ereg', 'Krt14', 'Cxcl16', 'Cldn7', 'Krt8', 'Cldn3', 'Tgfb3', 'Ccn5', 'Vim', 'Snai1', 'Snai2', 'Zeb1', 'Ly6e', 'Cdh2')
)

# Plot each gene set
for (set_name in names(gene_sets)) {
  genes <- gene_sets[[set_name]]
  p <- SpatialFeaturePlot(samp, features = genes, ncol = 4, pt.size = 3.5, stroke = 0) & 
    theme(legend.position = "right")
  SaveImage(paste0("Feature_", set_name), output_dir, width = 16, height = 12)
}

# --- 2. Spatially Variable Features (WARNING: Very slow) ---
# Note: markvariogram can take >10 minutes. Uncomment only if needed for revision.
# samp <- FindSpatiallyVariableFeatures(samp, assay = "SCT", 
#                                       features = VariableFeatures(samp)[1:1000], 
#                                       selection.method = "markvariogram")
# top.features <- head(SpatiallyVariableFeatures(samp, selection.method = "markvariogram"), 20)
# write.csv(top.features, file = file.path(output_dir, "SpatialMarkers_Top20.csv"), row.names = TRUE)

# --- 3. Cell Cycle Scoring ---
samp <- CellCycleScoring(samp, 
                         s.features = cc.genes.updated.2019$s.genes, 
                         g2m.features = cc.genes.updated.2019$g2m.genes, 
                         set.ident = TRUE)

# Plot cell cycle phases across spatial clusters
p_cc <- as_tibble(samp[[]]) %>%
  group_by(seurat_clusters, Phase) %>%
  count() %>%
  group_by(seurat_clusters) %>%
  mutate(percent = 100 * n / sum(n)) %>%
  ungroup() %>%
  ggplot(aes(x = seurat_clusters, y = percent, fill = Phase)) +
  geom_col() +
  ggtitle("Percentage of cell cycle phases per cluster") +
  theme_minimal()

ggsave(file.path(output_dir, "CellCycle_cluster.png"), p_cc, width = 8, height = 6, dpi = 300)

# Final Save
saveRDS(samp, file = file.path(output_dir, "samp_final.rds"))