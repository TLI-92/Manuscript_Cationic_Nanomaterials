# 05_go_kegg_gsea.R
# Description: GO, KEGG, and GSEA analyses for PTXNP vs PTX DEGs.
# Input: DEG table from 03_differential_expression.py

library(clusterProfiler)
library(enrichplot)
library(org.Mm.eg.db)
library(GOplot)
library(ggplot2)
library(stringr)
library(msigdbr) # Use this to avoid local .gmt file dependency
source("utils_go.R")

# --- 1. Configuration ---
input_csv <- "../results/scRNAseq/csv/_7_treatment_mkrs_Cancer_PTXNP_PTX_padj.csv" # From Python script
out_dir <- "../results/scRNAseq/GO_KEGG/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- 2. Load Data & Prepare Gene Lists ---
info <- read.csv(input_csv)
# Assume col 1 is logFC, col 2 is padj (Adjust based on your Python output)
# If Python output has row names as gene symbols:
up <- rownames(info[intersect(which(info[,2] < 0.05), which(info[,1] >= 0.25)), ])
down <- rownames(info[intersect(which(info[,2] < 0.05), which(info[,1] <= (-0.25))), ])

celltype <- "Cancer"
treatment <- "PTXNP_vs_PTX"

# Convert to Entrez IDs
gs_up <- bitr(up, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
gs_down <- bitr(down, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)

# --- 3. GO & KEGG ORA (Over-Representation Analysis) ---
# (Note: The original script only ran GO for 'down'. Adjust 'up' or 'down' as needed)
run_go <- function(gene_list, direction, celltype, treatment) {
  ego <- enrichGO(gene = gene_list$ENTREZID, OrgDb = org.Mm.eg.db, ont = "BP",
                  pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
  
  if (!is.null(ego)) {
    write.csv(ego, file = file.path(out_dir, paste("GO", celltype, treatment, direction, ".csv", sep="_")), row.names = FALSE)
    
    p_bar <- barplot(ego, showCategory = 20, title = paste("GO-BP", direction))
    SaveImage(paste("GO_barplot", celltype, treatment, direction, sep="_"), out_dir)
    
    p_dot <- dotplot(ego, showCategory = 20, font.size = 15, title = paste("GO-BP", direction))
    SaveImage(paste("GO_dotplot", celltype, treatment, direction, sep="_"), out_dir)
    
    # GOplot Preparation (optional for chord/bubble plots)
    GOplotIn_BP <- ego[1:10, c(1, 2, 6, 8)]
    GOplotIn_BP$geneID <- str_replace_all(GOplotIn_BP$geneID, '/', ',')
    names(GOplotIn_BP) <- c('ID', 'Term', 'adj_pval', 'Genes')
    GOplotIn_BP$Category <- "BP"
    
    genedata <- data.frame(ID = up, logFC = info[up, 1]) # Modify based on actual column
    circ_BP <- circle_dat_ty(GOplotIn_BP, genedata)
    
    pdf(file.path(out_dir, paste("GO_circleplot", celltype, treatment, direction, ".pdf", sep="_")))
    print(GOCircle(circ_BP))
    dev.off()
  }
}

run_go(gs_down, "down", celltype, treatment)

# KEGG (Optional, from your commented code)
run_kegg <- function(gene_list, direction, celltype, treatment) {
  kegg <- enrichKEGG(gene = gene_list$ENTREZID, organism = "mmu", pvalueCutoff = 0.05, qvalueCutoff = 0.2)
  if (!is.null(kegg)) {
    write.csv(kegg, file = file.path(out_dir, paste("KEGG", celltype, treatment, direction, ".csv", sep="_")), row.names = FALSE)
    SaveImage(paste("KEGG_dotplot", celltype, treatment, direction, sep="_"), out_dir)
  }
}
# run_kegg(gs_down, "down", celltype, treatment)

# --- 4. GSEA Analysis ---
# Instead of local .gmt, use msigdbr to get the exact same database
m_df <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "GO:BP")
m_list <- split(m_df$entrez_gene, m_df$gs_name)

# Prepare ranked list
info_gsea <- data.frame(SYMBOL = rownames(info), logFC = info[,1])
gene_gsea <- bitr(info_gsea$SYMBOL, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
info_merge <- merge(info_gsea, gene_gsea, by = "SYMBOL")
gsea_input <- info_merge$logFC
names(gsea_input) <- info_merge$ENTREZID
gsea_input <- sort(gsea_input, decreasing = TRUE)

# Run GSEA (GO)
set.seed(123)
gsea_go <- gseGO(geneList = gsea_input, OrgDb = org.Mm.eg.db, ont = "BP", pvalueCutoff = 0.5)
gsea_go <- setReadable(gsea_go, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
write.csv(gsea_go, file = file.path(out_dir, paste("GSEA_GO", celltype, treatment, ".csv", sep="_")), row.names = FALSE)

p_gsea <- dotplot(gsea_go, showCategory = 20, split = ".sign") + facet_grid(~.sign)
SaveImage(paste("GSEA_GO_dotplot", celltype, treatment, sep="_"), out_dir)

# Run GSEA (MSigDB Hallmark / custom .gmt)
set.seed(123)
egmt <- GSEA(gsea_input, TERM2GENE = m_list, pvalueCutoff = 0.5, verbose = FALSE)
if (!is.null(egmt)) {
  egmt1 <- setReadable(egmt, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
  write.csv(egmt1, file = file.path(out_dir, paste("GSEA_MSigDB", celltype, treatment, ".csv", sep="_")), row.names = FALSE)
  SaveImage(paste("GSEA_MSigDB_dotplot", celltype, treatment, sep="_"), out_dir)
}