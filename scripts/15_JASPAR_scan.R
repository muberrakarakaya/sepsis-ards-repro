# Script: 15_JASPAR_scan.R
# Purpose: Scan 3 promoters against ALL JASPAR CORE vertebrates motifs
# Uses manually downloaded JASPAR file (no package API)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in c("motifmatchr", "TFBSTools", "Biostrings", "dplyr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg)
}

library(motifmatchr)
library(TFBSTools)
library(Biostrings)
library(dplyr)

cat("========================================\n")
cat("Full JASPAR CORE Scan\n")
cat("========================================\n\n")

# === STEP 1: LOAD JASPAR PFMs FROM MANUAL DOWNLOAD ===
pfm_file <- "data/processed/JASPAR2024_CORE_vertebrates.txt"
if (!file.exists(pfm_file)) stop("File not found: ", pfm_file)

cat("Loading PFMs from:", pfm_file, "\n")
cat("File size:", round(file.info(pfm_file)$size / 1024), "KB\n")

# Bracketed JASPAR format -> PFMatrixList
pfms <- tryCatch(
  TFBSTools::readJASPARMatrix(pfm_file, matrixClass = "PFM"),
  error = function(e) {
    cat("readJASPARMatrix failed (", conditionMessage(e), "), trying universalmotif...\n")
    m <- universalmotif::read_jaspar(pfm_file)
    do.call(PFMatrixList, universalmotif::convert_motifs(m, class = "TFBSTools-PFMatrix"))
  }
)

# Take IDs and TF names straight from the file headers (">MA0002.1<tab>MA0002.1.RUNX1")
hdr <- sub("^>", "", grep("^>", readLines(pfm_file), value = TRUE))
hdr <- strsplit(hdr, "[\t ]+")
mat_id  <- sapply(hdr, `[`, 1)
tf_name <- sub("^MA[0-9]+\\.[0-9]+\\.", "", sapply(hdr, `[`, 2))

stopifnot(length(pfms) == length(mat_id))

pfms <- do.call(PFMatrixList, lapply(seq_along(pfms), function(i) {
  p <- pfms[[i]]
  p@ID   <- mat_id[i]
  p@name <- tf_name[i]
  p
}))
names(pfms) <- mat_id

cat("Loaded", length(pfms), "motifs\n")
cat("First 3:", paste(mat_id[1:3], tf_name[1:3], collapse = " | "), "\n\n")

# === STEP 2: SCAN PROMOTERS ===
promoter_files <- c(
  SGK1  = "data/processed/SGK1_promoter.fa",
  DYSF  = "data/processed/DYSF_promoter.fa",
  MSRB1 = "data/processed/MSRB1_promoter.fa"
)

all_results <- list()

for (gene in names(promoter_files)) {
  cat("=== Scanning:", gene, "===\n")
  seqs <- readDNAStringSet(promoter_files[gene])[1]
  cat("  Sequence length:", width(seqs), "bp\n")
  
  matches <- matchMotifs(pfms, seqs, out = "positions", p.cutoff = 1e-4, bg = "even")
  n_sites <- vapply(matches, function(m) length(m[[1]]), integer(1))
  hit     <- n_sites > 0
  
  if (!any(hit)) {
    cat("  No matches found\n\n")
    next
  }

  idx <- which(hit)
  result_df <- data.frame(
    Gene     = gene,
    MatrixID = mat_id[idx],
    TF       = tf_name[idx],
    Sites    = as.integer(n_sites[idx]),
    stringsAsFactors = FALSE
  )

  unique_tfs_norm <- length(unique(toupper(result_df$TF)))
  cat("  Unique TFs (case-normalized):", unique_tfs_norm, "\n")
  cat("  Total binding sites:", sum(result_df$Sites), "\n\n")
  
  all_results[[gene]] <- result_df
}

# === STEP 3: COMBINE AND SAVE ===
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
final <- bind_rows(all_results)
write.csv(final, "results/tables/Fig8_TF_predictions_JASPAR_full.csv", row.names = FALSE)

# === STEP 4: SUMMARY ===
cat("========================================\n")
cat("=== FINAL SUMMARY ===\n")
cat("========================================\n")

summary_df <- data.frame()
for (gene in names(all_results)) {
  n_norm <- length(unique(toupper(all_results[[gene]]$TF)))
  n_site <- sum(all_results[[gene]]$Sites)
  summary_df <- rbind(summary_df,
                      data.frame(Gene = gene, TFs = n_norm, Sites = n_site))
}
print(summary_df)

cat("\n=== Paper comparison ===\n")
cat("SGK1=173, DYSF=172, MSRB1=140\n\n")

# Shared TFs
shared <- final %>%
  mutate(TF_norm = toupper(TF)) %>%
  distinct(Gene, TF_norm) %>%
  group_by(TF_norm) %>%
  summarise(n_genes = n(), genes = paste(Gene, collapse = ","), .groups = "drop") %>%
  filter(n_genes >= 2) %>%
  arrange(desc(n_genes))

cat("TFs shared across ≥2 genes:", nrow(shared), "\n")
print(head(shared, 20))
write.csv(shared, "results/tables/Fig8_TF_shared_JASPAR.csv", row.names = FALSE)

cat("\nSaved:\n")
cat("  results/tables/Fig8_TF_predictions_JASPAR_full.csv\n")
cat("  results/tables/Fig8_TF_shared_JASPAR.csv\n")