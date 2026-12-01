# Script: 03b_diagnose_MSRB1.R
# Purpose: Diagnose why MSRB1 is missing from the ARDS DEG list
#         and test alternative sample selections/thresholds

library(limma)
library(dplyr)

# 1. Reload and prepare data (same as 03_DEG_genelevel.R)
cat("Reloading gene-level data...\n")
gse <- readRDS("data/raw/GSE32707_raw.rds")
expr_data <- log2(exprs(gse[[1]]) + 1)
pheno_data <- pData(gse[[1]])

# Reload the annotation (already downloaded)
library(GEOquery)
gpl <- getGEO("GPL10558", destdir = "data/raw")
probe_annotation <- data.frame(
  ID = gpl@dataTable@table$ID,
  Symbol = gpl@dataTable@table$Symbol,
  stringsAsFactors = FALSE
) %>% filter(!is.na(Symbol), Symbol != "", !grepl("///", Symbol))

# Collapse to gene level
expr_data <- expr_data[rownames(expr_data) %in% probe_annotation$ID, ]
n_samples <- ncol(expr_data)
expr_df <- as.data.frame(expr_data)
expr_df$Probe  <- rownames(expr_df)
expr_df$Symbol <- probe_annotation$Symbol[match(expr_df$Probe, probe_annotation$ID)]
expr_df$Mean   <- rowMeans(expr_df[, 1:n_samples], na.rm = TRUE)

gene_level <- expr_df %>%
  group_by(Symbol) %>%
  slice_max(Mean, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  as.data.frame()

gene_expr <- as.matrix(gene_level[, 1:n_samples])
rownames(gene_expr) <- gene_level$Symbol

# 2. Define full groups
group_full <- rep(NA, nrow(pheno_data))
group_full[grepl("untreated", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "Control"
group_full[grepl("Sepsis", pheno_data$source_name_ch1, ignore.case = TRUE)]   <- "Sepsis"
group_full[grepl("se/ARDS", pheno_data$source_name_ch1, ignore.case = TRUE)]  <- "ARDS"
group_full <- factor(group_full, levels = c("Control", "Sepsis", "ARDS"))

# 3. SCENARIO A: All samples (current approach)
cat("\n=== SCENARIO A: All samples (Day 0 + Day 7) ===\n")
keep <- !is.na(group_full)
expr_A <- gene_expr[, keep]
group_A <- group_full[keep]

design_A <- model.matrix(~ 0 + group_A)
colnames(design_A) <- levels(group_A)
fit_A <- lmFit(expr_A, design_A)
contrast_A <- makeContrasts(
  Sepsis_vs_Control = Sepsis - Control,
  ARDS_vs_Control   = ARDS - Control,
  levels = design_A
)
fit2_A <- eBayes(contrasts.fit(fit_A, contrast_A))

# Check MSRB1 specifically in Scenario A
msrb1_A <- topTable(fit2_A, coef = "ARDS_vs_Control", number = Inf)
msrb1_row <- msrb1_A["MSRB1", ]
cat("MSRB1 (ARDS vs Control):\n")
cat("  logFC =", round(msrb1_row$logFC, 4), "\n")
cat("  adj.P.Val =", format(msrb1_row$adj.P.Val, scientific = TRUE), "\n")
cat("  Passes adj.P<0.05?", msrb1_row$adj.P.Val < 0.05, "\n")
cat("  Passes |logFC|>1?", abs(msrb1_row$logFC) > 1, "\n")

# 4. SCENARIO B: Day 0 only
cat("\n=== SCENARIO B: Day 0 only ===\n")
group_day0 <- rep(NA, nrow(pheno_data))
group_day0[grepl("untreated", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "Control"
group_day0[grepl("Sepsis Day 0", pheno_data$source_name_ch1, fixed = TRUE)] <- "Sepsis"
group_day0[grepl("ARDS Day 0", pheno_data$source_name_ch1, fixed = TRUE)]  <- "ARDS"
group_day0 <- factor(group_day0, levels = c("Control", "Sepsis", "ARDS"))
print(table(group_day0))

keep_B <- !is.na(group_day0)
expr_B <- gene_expr[, keep_B]
group_B <- group_day0[keep_B]

design_B <- model.matrix(~ 0 + group_B)
colnames(design_B) <- levels(group_B)
fit_B <- lmFit(expr_B, design_B)
contrast_B <- makeContrasts(
  Sepsis_vs_Control = Sepsis - Control,
  ARDS_vs_Control   = ARDS - Control,
  levels = design_B
)
fit2_B <- eBayes(contrasts.fit(fit_B, contrast_B))

msrb1_B <- topTable(fit2_B, coef = "ARDS_vs_Control", number = Inf)["MSRB1", ]
cat("MSRB1 (ARDS vs Control, Day 0 only):\n")
cat("  logFC =", round(msrb1_B$logFC, 4), "\n")
cat("  adj.P.Val =", format(msrb1_B$adj.P.Val, scientific = TRUE), "\n")

# Compare DEG counts in Scenario B
for (lfc_thr in c(1.0, 0.8, 0.6)) {
  deg_s_B <- topTable(fit2_B, coef = "Sepsis_vs_Control", number = Inf, p.value = 0.05, lfc = lfc_thr)
  deg_a_B <- topTable(fit2_B, coef = "ARDS_vs_Control", number = Inf, p.value = 0.05, lfc = lfc_thr)
  cat(sprintf("  Day0 | logFC>%.1f: Sepsis=%d, ARDS=%d\n", lfc_thr, nrow(deg_s_B), nrow(deg_a_B)))
}

# 5. Check the actual MSRB1 value in Scenario A
cat("\n=== Summary: MSRB1 in ARDS comparison ===\n")
cat("Full (A):  logFC =", round(msrb1_row$logFC, 4), 
    "| adj.P =", format(msrb1_row$adj.P.Val, digits = 3), 
    "| Passes |logFC|>1?", abs(msrb1_row$logFC) > 1, "\n")
cat("Day0 (B):  logFC =", round(msrb1_B$logFC, 4), 
    "| adj.P =", format(msrb1_B$adj.P.Val, digits = 3), 
    "| Passes |logFC|>1?", abs(msrb1_B$logFC) > 1, "\n")

cat("\n=== Also check the other 2 key genes ===\n")
for (g in c("SGK1", "DYSF")) {
  row_A <- msrb1_A[g, ]
  cat(g, "- logFC =", round(row_A$logFC, 3), 
      "| adj.P =", format(row_A$adj.P.Val, digits = 3), "\n")
}