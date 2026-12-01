# Script: 01_download_GEO.R
# Purpose: Download all GEO datasets used in the paper (GSE32707, GSE154918, GSE28750, GSE185263)

# Install GEOquery if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("GEOquery", quietly = TRUE))
  BiocManager::install("GEOquery")

library(GEOquery)

# Create directory for raw data
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)

# List of GEO IDs
gse_ids <- c("GSE32707", "GSE154918", "GSE28750", "GSE185263")

# Download each dataset
for (gse in gse_ids) {
  cat("\n=========================================\n")
  cat("Downloading:", gse, "\n")
  cat("=========================================\n")
  
  # getGEO downloads the series matrix file
  # GSEMatrix = TRUE downloads the pre-processed expression matrix
  gse_data <- getGEO(GEO = gse, 
                     destdir = "data/raw", 
                     GSEMatrix = TRUE, 
                     getGPL = FALSE) # Don't download platform data to save time
  
  # Save the raw data as an RDS file for quick loading later
  saveRDS(gse_data, file = paste0("data/raw/", gse, "_raw.rds"))
  cat("Successfully saved:", gse, "to data/raw/\n")
}

cat("\nAll datasets downloaded successfully!\n")