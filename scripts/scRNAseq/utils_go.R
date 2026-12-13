# utils_go.R
# Description: Custom utility functions for GO/KEGG analysis and plotting.

library(ggplot2)
library(stringr)

# Custom function to prepare data for GOplot
circle_dat_ty <- function(terms, genes) {
  colnames(terms) <- tolower(colnames(terms))
  tgenes <- strsplit(as.vector(terms$genes), ", ")
  if (length(tgenes[[1]]) == 1) tgenes <- strsplit(as.vector(terms$genes), ",")
  
  count <- sapply(1:length(tgenes), function(x) length(tgenes[[x]]))
  logFC <- sapply(unlist(tgenes), function(x) genes$logFC[match(x, genes$ID)])
  
  if (class(logFC) == "factor") {
    logFC <- gsub(",", ".", gsub("\\.", "", logFC))
    logFC <- as.numeric(logFC)
  }
  
  s <- 1
  zsc <- c()
  for (c in 1:length(count)) {
    value <- 0
    e <- s + count[c] - 1
    value <- sapply(logFC[s:e], function(x) ifelse(x > 0, 1, -1))
    zsc <- c(zsc, sum(value) / sqrt(count[c]))
    s <- e + 1
  }
  
  if (is.null(terms$id)) {
    df <- data.frame(category = rep(as.character(terms$category), count), 
                     term = rep(as.character(terms$term), count), 
                     count = rep(count, count), genes = as.character(unlist(tgenes)), 
                     logFC = logFC, adj_pval = rep(terms$adj_pval, count), 
                     zscore = rep(zsc, count), stringsAsFactors = FALSE)
  } else {
    df <- data.frame(category = rep(as.character(terms$category), count), 
                     ID = rep(as.character(terms$id), count), 
                     term = rep(as.character(terms$term), count), 
                     count = rep(count, count), genes = as.character(unlist(tgenes)), 
                     logFC = logFC, adj_pval = rep(terms$adj_pval, count), 
                     zscore = rep(zsc, count), stringsAsFactors = FALSE)
  }
  return(df)
}

# Save plots in multiple formats
SaveImage <- function(filename, dir, width = 10, height = 8, units = "in", res = 300) {
  if (!endsWith(filename, ".png")) filename <- paste(filename, ".png", sep = "")
  
  pdf_dir <- file.path(dir, "PDF")
  dir.create(pdf_dir, showWarnings = FALSE, recursive = TRUE)
  
  ggsave(filename, path = dir, width = width, height = height, units = units, dpi = res)
  ggsave(gsub(".png$", ".pdf", filename), path = pdf_dir, width = width, height = height, units = units, dpi = res)
}