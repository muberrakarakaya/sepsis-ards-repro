# Script: 02_DEG_analysis.R
# Purpose: Perform differential expression analysis using limma
# Fixed: Apply log2 transformation to the expression data before limma analysis

# Install required packages if not present
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")

library(limma)
library(dplyr)

# 1. Load the raw data
cat("Loading GSE32707 data...\n")
gse <- readRDS("data/raw/GSE32707_raw.rds")
expr_data <- exprs(gse[[1]])
pheno_data <- pData(gse[[1]])

cat("Original expression matrix dimensions:", dim(expr_data), "\n")
cat("Original range - Min:", min(expr_data, na.rm = TRUE), 
    "| Max:", max(expr_data, na.rm = TRUE), "\n")

# 2. DIAGNOSTIC: Check if log2 transformation is needed
# If the max value is very high (>50), the data is likely on a linear scale
if (max(expr_data, na.rm = TRUE) > 50) {
  cat("Data appears to be on a LINEAR scale. Applying log2(x+1) transformation...\n")
  expr_data <- log2(expr_data + 1)
  cat("After log2 - Min:", min(expr_data, na.rm = TRUE), 
      "| Max:", max(expr_data, na.rm = TRUE), "\n")
} else {
  cat("Data already appears to be log2-transformed. Skipping transformation.\n")
}

# 3. Create a clean grouping variable based on source_name_ch1
cat("\nDefining groups...\n")
group <- rep(NA, nrow(pheno_data))
group[grepl("untreated", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "Control"
group[grepl("Sepsis", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "Sepsis"
group[grepl("se/ARDS", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "ARDS"
group <- factor(group, levels = c("Control", "Sepsis", "ARDS"))
print(table(group))

# 4. Filter out SIRS samples
keep_samples <- !is.na(group)
expr_data <- expr_data[, keep_samples]
group <- group[keep_samples]
cat("Expression matrix after filtering:", dim(expr_data), "\n")

# 5. Create design matrix and fit model
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

cat("Fitting linear model...\n")
fit <- lmFit(expr_data, design)

# 6. Define contrasts
contrast_matrix <- makeContrasts(
  Sepsis_vs_Control = Sepsis - Control,
  ARDS_vs_Control   = ARDS - Control,
  levels = design
)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# 7. Extract DEGs
cat("\nExtracting differentially expressed genes...\n")

# Try with standard threshold (adj.P.Val < 0.05 and |logFC| > 1)
deg_sepsis <- topTable(fit2, coef = "Sepsis_vs_Control", number = Inf, p.value = 0.05, lfc = 1)
deg_ards   <- topTable(fit2, coef = "ARDS_vs_Control",   number = Inf, p.value = 0.05, lfc = 1)

cat("========================================\n")
cat("Paper reports: Sepsis vs Control = 489 DEGs\n")
cat("Our result:   Sepsis vs Control =", nrow(deg_sepsis), "DEGs\n")
cat("----------------------------------------\n")
cat("Paper reports: ARDS vs Control = 493 DEGs\n")
cat("Our result:   ARDS vs Control =", nrow(deg_ards), "DEGs\n")
cat("========================================\n")

# 8. Also try a stricter threshold to see which matches the paper
cat("\n--- Trying stricter threshold (adj.P.Val < 0.01) ---\n")
deg_sepsis_strict <- topTable(fit2, coef = "Sepsis_vs_Control", number = Inf, p.value = 0.01, lfc = 1)
deg_ards_strict   <- topTable(fit2, coef = "ARDS_vs_Control",   number = Inf, p.value = 0.01, lfc = 1)
cat("Sepsis (adj.P<0.01):", nrow(deg_sepsis_strict), "DEGs\n")
cat("ARDS   (adj.P<0.01):", nrow(deg_ards_strict), "DEGs\n")

# 9. Save the default results
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
write.csv(deg_sepsis, "results/tables/DEG_Sepsis_vs_Control.csv", row.names = TRUE)
write.csv(deg_ards,   "results/tables/DEG_ARDS_vs_Control.csv",   row.names = TRUE)

# 10. Print top 5 DEGs to verify logFC values are reasonable now
cat("\nTop 5 DEGs in Sepsis vs Control (logFC should now be between -5 and +5):\n")
print(head(deg_sepsis[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")], 5))