# utils.R
# Description: Custom utility functions for spatial transcriptomics analysis.

library(ggplot2)

# Save plots in PNG, PDF, and EPS formats simultaneously
SaveImage <- function(filename, dir, width = 12, height = 9, units = "in", res = 300) {
  if (!endsWith(filename, ".png")) {
    filename <- paste(filename, ".png", sep = "")
  }
  
  # Create subdirectories for different formats if they don't exist
  pdf_dir <- file.path(dir, "PDF")
  dir.create(pdf_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Save PNG
  ggsave(filename, path = dir, width = width, height = height, units = units, dpi = res)
  
  # Save PDF
  pdf_filename <- gsub(".png$", ".pdf", filename)
  ggsave(pdf_filename, path = pdf_dir, width = width, height = height, units = units, dpi = res)
  
  # Save EPS (optional, sometimes slow)
  eps_filename <- gsub(".png$", ".eps", filename)
  ggsave(eps_filename, device = "eps", path = pdf_dir, width = width, height = height, units = units, dpi = res)
}