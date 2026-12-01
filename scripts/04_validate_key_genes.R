# Script: 04_validate_key_genes.R
# Purpose: Validate SGK1, DYSF, MSRB1 in external datasets
# Note: MSRB1 is known as SEPX1 in older platforms

library(GEOquery)
library(dplyr)

# 1. Function to check gene presence in a GSE
check_gene_in_gse <- function(gse_id, gene_aliases) {
  cat("\n========================================\n")
  cat("Checking:", gse_id, "\n")
  cat("========================================\n")
  
  # Load data
  gse <- readRDS(paste0("data/raw/", gse_id, "_raw.rds"))
  expr <- exprs(gse[[1]])
  pheno <- pData(gse[[1]])
  
  cat("Dimensions:", dim(expr), "\n")
  cat("Platform:", annotation(gse[[1]]), "\n")
  
  # Get annotation for this platform
  gpl_id <- annotation(gse[[1]])
  gpl <- getGEO(gpl_id, destdir = "data/raw")
  annot <- gpl@dataTable@table
  
  # Find the Symbol column (different platforms have different column names)
  symbol_col <- NULL
  for (col in c("Symbol", "GENE_SYMBOL", "Gene symbol", "Gene Symbol", "ILMN_Gene")) {
    if (col %in% colnames(annot)) {
      symbol_col <- col
      break
    }
  }
  
  if (is.null(symbol_col)) {
    cat("  Could not find gene symbol column. Available columns:\n")
    print(colnames(annot))
    return(NULL)
  }
  
  cat("  Using symbol column:", symbol_col, "\n")
  
  # Search for each alias
  results <- list()
  for (gene in gene_aliases) {
    hits <- annot[grepl(gene, annot[[symbol_col]], ignore.case = TRUE), "ID"]
    probes <- hits[hits %in% rownames(expr)]
    
    if (length(probes) > 0) {
      cat("  Gene", gene, "-> Found", length(probes), "probe(s) in expression matrix\n")
      cat("    Probe IDs:", paste(probes, collapse = ", "), "\n")
      results[[gene]] <- probes
    } else {
      cat("  Gene", gene, "-> NOT found\n")
      results[[gene]] <- character(0)
    }
  }
  
  return(list(expr = expr, pheno = pheno, results = results, annot = annot, symbol_col = symbol_col))
}

# 2. Check each validation dataset
key_genes <- c("SGK1", "DYSF", "MSRB1", "SEPX1")

val1 <- check_gene_in_gse("GSE154918", key_genes)
val2 <- check_gene_in_gse("GSE28750",  key_genes)
val3 <- check_gene_in_gse("GSE185263", key_genes)

# 3. Summary
cat("\n\n========================================\n")
cat("SUMMARY: Gene presence across validation sets\n")
cat("========================================\n")
cat(sprintf("%-10s | GSE154918 | GSE28750 | GSE185263\n", "Gene"))
cat(paste(rep("-", 45), collapse = ""), "\n")
for (gene in key_genes) {
  status1 <- ifelse(length(val1$results[[gene]]) > 0, "YES", "no")
  status2 <- ifelse(length(val2$results[[gene]]) > 0, "YES", "no")
  status3 <- ifelse(length(val3$results[[gene]]) > 0, "YES", "no")
  cat(sprintf("%-10s | %-9s | %-8s | %-10s\n", gene, status1, status2, status3))
}