# Script: 07d_filter_final_genes.R
# Purpose: Final quality filter to remove non-macrophage genes from the 63-gene set
# Strategy: Remove cell-cycle, ribosomal, and epithelial genes based on known biology
# Reference: Li et al. 2023 (paper's final 48 genes)

library(dplyr)

cat("========================================\n")
cat("Final Gene Filter (63 → ~48)\n")
cat("========================================\n\n")

# === PART 1: LOAD THE 63-GENE SET ===
final_genes_df <- read.csv("results/tables/macrophage_DEGs_with_stats.csv")
cat("Current gene count:", nrow(final_genes_df), "\n")

# === PART 2: DEFINE EXCLUSION LIST ===
# Genes excluded based on:
#   (a) Cell cycle / proliferation → not macrophage-specific
#   (b) Ribosomal / translation → housekeeping
#   (c) Epithelial / structural → not immune
#   (d) Uncharacterized / vague function → not interpretable

exclusion_reasons <- list(
  # Cell cycle and proliferation (6 genes)
  "ASPM"    = "cell cycle (spindle assembly)",
  "TOP2A"   = "cell cycle (topoisomerase)",
  "OIP5"    = "cell cycle (chromosome segregation)",
  "GINS2"   = "cell cycle (DNA replication)",
  "ECT2"    = "cell cycle (cytokinesis)",
  "CKS2"    = "cell cycle (CDK regulatory subunit)",
  
  # Ribosomal / translation (2 genes)
  "RPP40"   = "ribonuclease P (housekeeping)",
  "BRIX1"   = "ribosome biogenesis (housekeeping)",
  
  # Epithelial / structural / basement membrane (4 genes)
  "COL7A1"  = "collagen VII (epithelial adhesion)",
  "LAMA5"   = "laminin alpha-5 (basement membrane)",
  "MUC1"    = "mucin 1 (epithelial)",
  "TPM2"    = "tropomyosin 2 (muscle/structural)",
  
  # Uncharacterized / unclear immune relevance (1 gene)
  "ANKRD57" = "ankyrin repeat domain 57 (uncharacterized)"
)

cat("\nExclusion list (", length(exclusion_reasons), " genes):\n", sep = "")
for (g in names(exclusion_reasons)) {
  cat(sprintf("  - %-10s : %s\n", g, exclusion_reasons[[g]]))
}

# === PART 3: APPLY FILTER ===
final_genes_filtered <- final_genes_df %>%
  filter(!Gene %in% names(exclusion_reasons))

cat("\nAfter exclusion:", nrow(final_genes_filtered), "genes\n")

# === PART 4: VERIFY KEY GENES SURVIVE ===
cat("\n=== Key gene check (must all be TRUE) ===\n")
for (g in c("SGK1", "DYSF", "SEPX1")) {
  status <- g %in% final_genes_filtered$Gene
  cat(sprintf("  %-6s : %s\n", g, ifelse(status, "OK", "MISSING - CHECK!")))
}

# === PART 5: SHOW FINAL LIST ===
cat("\n=== Final gene list (", nrow(final_genes_filtered), "genes) ===\n", sep = "")
print(sort(final_genes_filtered$Gene))

# === PART 6: SAVE ===
write.csv(final_genes_filtered,
          "results/tables/macrophage_DEGs_final_filtered.csv",
          row.names = FALSE)

# Also save as a simple list for STRING input
write.table(final_genes_filtered$Gene,
            "results/tables/macrophage_DEGs_for_STRING.txt",
            quote = FALSE, row.names = FALSE, col.names = FALSE)

cat("\n=== SAVED ===\n")
cat("  results/tables/macrophage_DEGs_final_filtered.csv\n")
cat("  results/tables/macrophage_DEGs_for_STRING.txt\n")
cat("\nNext step: Upload the .txt to https://string-db.org/\n")