# Script: 04b_download_RNAseq.R
# Purpose: Download supplementary files for RNA-seq datasets (GSE154918, GSE185263)

library(GEOquery)
library(data.table)

# 1. Download supplementary files for GSE154918
cat("=== Downloading GSE154918 supplementary files ===\n")
getGEOSuppFiles("GSE154918", baseDir = "data/raw", filter_regex = ".*(count|fpkm|tpm|expr|matrix).*")

# List what was downloaded
files_154918 <- list.files("data/raw/GSE154918", full.names = TRUE)
cat("Downloaded files:\n")
print(files_154918)

# 2. Download supplementary files for GSE185263
cat("\n=== Downloading GSE185263 supplementary files ===\n")
getGEOSuppFiles("GSE185263", baseDir = "data/raw", filter_regex = ".*(count|fpkm|tpm|expr|matrix).*")

files_185263 <- list.files("data/raw/GSE185263", full.names = TRUE)
cat("Downloaded files:\n")
print(files_185263)

# 3. Peek at each file to understand its structure
cat("\n=== Peeking at GSE154918 files ===\n")
for (f in files_154918) {
  if (grepl("\\.gz$", f)) {
    cat("\n--- File:", basename(f), "---\n")
    peek <- tryCatch(
      fread(f, nrows = 3),
      error = function(e) readLines(gzfile(f), n = 3)
    )
    print(peek)
  }
}

cat("\n=== Peeking at GSE185263 files ===\n")
for (f in files_185263) {
  if (grepl("\\.gz$", f)) {
    cat("\n--- File:", basename(f), "---\n")
    peek <- tryCatch(
      fread(f, nrows = 3),
      error = function(e) readLines(gzfile(f), n = 3)
    )
    print(peek)
  }
}