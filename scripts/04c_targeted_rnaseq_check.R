# Script: 04c_targeted_rnaseq_check.R
# Purpose: Quick targeted check of SGK1, DYSF, MSRB1 in RNA-seq data
# Note: Full DEG analysis requires DESeq2, but for validation we just need directionality

library(data.table)
library(dplyr)

# 1. ENSEMBL IDs for our 3 genes (known from Ensembl)
gene_map <- data.frame(
  Symbol   = c("SGK1", "DYSF", "MSRB1"),
  EnsemblID = c("ENSG00000118515", "ENSG00000135636", "ENSG00000171320"),
  stringsAsFactors = FALSE
)

# 2. Load GSE185263 raw counts
cat("=== GSE185263 Targeted Check ===\n")
counts <- fread("data/raw/GSE185263/GSE185263_raw_counts.csv.gz")

# Filter to only our 3 genes
target_counts <- counts[ensembl_gene_id %in% gene_map$EnsemblID, ]
cat("Found", nrow(target_counts), "of 3 target genes\n")

# Add symbol names
target_counts$Symbol <- gene_map$Symbol[match(target_counts$ensembl_gene_id, gene_map$EnsemblID)]

# 3. Identify sample groups from column names
sample_cols <- setdiff(colnames(counts), "ensembl_gene_id")

# Sepsis samples start with "sep", controls start with "hc"
sepsis_cols <- sample_cols[grepl("^sep", sample_cols)]
control_cols <- sample_cols[grepl("^hc",  sample_cols)]

cat("Sepsis samples:", length(sepsis_cols), "\n")
cat("Control samples:", length(control_cols), "\n")

# 4. Log2-CPM normalization (simple, for visualization)
# Add pseudocount to avoid log(0)
log_cpm <- function(x, lib_size) log2((x + 1) / (lib_size + 1) * 1e6)

# Compute library sizes per sample
lib_sizes <- colSums(counts[, ..sample_cols])

# 5. Compute mean expression per group for each gene
cat("\n=== Expression comparison (log2-CPM) ===\n")
cat(sprintf("%-8s | %10s | %10s | %10s | %10s\n", 
            "Gene", "Ctrl mean", "Sepsis mean", "log2FC", "Direction"))
cat(paste(rep("-", 60), collapse = ""), "\n")

for (i in 1:nrow(target_counts)) {
  gene <- target_counts$Symbol[i]
  ctrl_expr <- log_cpm(target_counts[i, ..control_cols] %>% unlist(), 
                       lib_sizes[control_cols])
  sep_expr  <- log_cpm(target_counts[i, ..sepsis_cols]  %>% unlist(), 
                       lib_sizes[sepsis_cols])
  
  ctrl_mean <- mean(ctrl_expr, na.rm = TRUE)
  sep_mean  <- mean(sep_expr,  na.rm = TRUE)
  logfc     <- sep_mean - ctrl_mean
  direction <- ifelse(logfc > 0, "UP in sepsis", "DOWN in sepsis")
  
  cat(sprintf("%-8s | %10.3f | %10.3f | %10.3f | %10s\n",
              gene, ctrl_mean, sep_mean, logfc, direction))
}

cat("\n=== Interpretation ===\n")
cat("Paper expects: SGK1 DOWN in ARDS, DYSF UP in ARDS, MSRB1 variable\n")
cat("Note: GSE185263 is sepsis (not specifically ARDS), so direction may differ\n")