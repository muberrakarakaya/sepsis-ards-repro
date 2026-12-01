# Script: 03_DEG_genelevel.R
# Purpose: Collapse probes to gene symbols and re-run DEG analysis
# Fixed: Correctly select only numeric sample columns (avoid Probe character column)

# Install packages if needed
if (!requireNamespace("GEOquery", quietly = TRUE)) BiocManager::install("GEOquery")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")

library(GEOquery)
library(limma)
library(dplyr)

# 1. Download platform annotation (GPL10558 = Illumina HumanHT-12 V4)
cat("Downloading platform annotation (GPL10558)...\n")
gpl <- getGEO("GPL10558", destdir = "data/raw")

# Extract probe-to-symbol mapping
probe_annotation <- data.frame(
  ID     = gpl@dataTable@table$ID,
  Symbol = gpl@dataTable@table$Symbol,
  stringsAsFactors = FALSE
)

# Keep only probes with a single valid gene symbol
probe_annotation <- probe_annotation %>%
  filter(!is.na(Symbol), Symbol != "", !grepl("///", Symbol))

cat("Probes with valid gene symbols:", nrow(probe_annotation), "\n")
cat("Unique genes:", length(unique(probe_annotation$Symbol)), "\n")

# 2. Load expression data
cat("\nLoading GSE32707...\n")
gse <- readRDS("data/raw/GSE32707_raw.rds")
expr_data <- exprs(gse[[1]])
pheno_data <- pData(gse[[1]])

if (max(expr_data, na.rm = TRUE) > 50) {
  cat("Applying log2 transformation...\n")
  expr_data <- log2(expr_data + 1)
}

# 3. Keep only probes that map to a valid gene
expr_data <- expr_data[rownames(expr_data) %in% probe_annotation$ID, ]
cat("Expression matrix after probe filter:", dim(expr_data), "\n")

# Save the number of sample columns BEFORE adding metadata
n_samples <- ncol(expr_data)
cat("Number of sample columns:", n_samples, "\n")

# 4. Collapse probes to gene level
cat("Collapsing probes to gene symbols...\n")
expr_df <- as.data.frame(expr_data)
expr_df$Probe  <- rownames(expr_df)
expr_df$Symbol <- probe_annotation$Symbol[match(expr_df$Probe, probe_annotation$ID)]

# Compute mean expression per probe (only over sample columns 1:n_samples)
expr_df$Mean <- rowMeans(expr_df[, 1:n_samples], na.rm = TRUE)

# For each gene, keep the probe with the highest mean expression
gene_level <- expr_df %>%
  group_by(Symbol) %>%
  slice_max(Mean, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  as.data.frame()

cat("Gene-level table dimensions:", dim(gene_level), "\n")

# 5. IMPORTANT FIX: Select ONLY the numeric sample columns (1:n_samples)
# Do NOT use negative indexing or the Probe/Symbol/Mean columns
sample_cols <- 1:n_samples
gene_expr <- as.matrix(gene_level[, sample_cols])

# Set gene symbols as row names
rownames(gene_expr) <- gene_level$Symbol

cat("Gene-level expression matrix:", dim(gene_expr), "\n")
cat("Class of matrix:", class(gene_expr), "| Type:", typeof(gene_expr), "\n")
cat("Any NA values?", any(is.na(gene_expr)), "\n")

# 6. Define groups
cat("\nDefining groups...\n")
group <- rep(NA, nrow(pheno_data))
group[grepl("untreated", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "Control"
group[grepl("Sepsis", pheno_data$source_name_ch1, ignore.case = TRUE)]   <- "Sepsis"
group[grepl("se/ARDS", pheno_data$source_name_ch1, ignore.case = TRUE)]  <- "ARDS"
group <- factor(group, levels = c("Control", "Sepsis", "ARDS"))
print(table(group))

# 7. Filter out SIRS samples
keep_samples <- !is.na(group)
gene_expr <- gene_expr[, keep_samples]
group <- group[keep_samples]
cat("After SIRS filter:", dim(gene_expr), "| Samples:", length(group), "\n")

# 8. Fit linear model
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

cat("Fitting linear model...\n")
fit <- lmFit(gene_expr, design)
contrast_matrix <- makeContrasts(
  Sepsis_vs_Control = Sepsis - Control,
  ARDS_vs_Control   = ARDS - Control,
  levels = design
)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# 9. Test different thresholds
cat("\n=== Testing different thresholds ===\n")
thresholds <- list(
  list(name = "adj.P<0.05, |logFC|>1",   pval = 0.05, lfc = 1),
  list(name = "adj.P<0.05, |logFC|>1.5", pval = 0.05, lfc = 1.5),
  list(name = "adj.P<0.01, |logFC|>1",   pval = 0.01, lfc = 1),
  list(name = "adj.P<0.05, |logFC|>0.5", pval = 0.05, lfc = 0.5)
)

for (thr in thresholds) {
  deg_s <- topTable(fit2, coef = "Sepsis_vs_Control", number = Inf, 
                    p.value = thr$pval, lfc = thr$lfc)
  deg_a <- topTable(fit2, coef = "ARDS_vs_Control", number = Inf, 
                    p.value = thr$pval, lfc = thr$lfc)
  cat(sprintf("%-25s | Sepsis: %4d | ARDS: %4d\n", 
              thr$name, nrow(deg_s), nrow(deg_a)))
}

cat("\n*** Paper reports: Sepsis = 489, ARDS = 493 ***\n")

# 10. Save results (default threshold)
deg_sepsis <- topTable(fit2, coef = "Sepsis_vs_Control", number = Inf, p.value = 0.05, lfc = 1)
deg_ards   <- topTable(fit2, coef = "ARDS_vs_Control",   number = Inf, p.value = 0.05, lfc = 1)

write.csv(deg_sepsis, "results/tables/DEG_Sepsis_genelevel.csv", row.names = TRUE)
write.csv(deg_ards,   "results/tables/DEG_ARDS_genelevel.csv",   row.names = TRUE)
cat("\nResults saved to results/tables/\n")

# 11. Check if the paper's 3 key genes are in our DEG lists
key_genes <- c("SGK1", "DYSF", "MSRB1")
cat("\n=== Checking paper's key genes ===\n")
cat("SGK1 in ARDS DEGs?",  "SGK1"  %in% rownames(deg_ards), "\n")
cat("DYSF in ARDS DEGs?",  "DYSF"  %in% rownames(deg_ards), "\n")
cat("MSRB1 in ARDS DEGs?", "MSRB1" %in% rownames(deg_ards), "\n")

# 12. Print top 5 DEGs to verify logFC values look reasonable
cat("\nTop 5 ARDS DEGs (should have logFC between -5 and +5):\n")
print(head(deg_ards[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")], 5))