# Script: 03c_find_MSRB1.R
# Purpose: Locate MSRB1 in the annotation using known aliases

library(GEOquery)
library(dplyr)

# 1. Reload annotation
gpl <- getGEO("GPL10558", destdir = "data/raw")
annot <- data.frame(
  ID     = gpl@dataTable@table$ID,
  Symbol = gpl@dataTable@table$Symbol,
  stringsAsFactors = FALSE
)

# 2. Search for all possible aliases of MSRB1
aliases <- c("MSRB1", "SEPX1", "SELR", "SEPR", "SELX")
cat("=== Searching for MSRB1 aliases in GPL10558 ===\n\n")

for (alias in aliases) {
  hits <- annot %>% filter(grepl(alias, Symbol, ignore.case = TRUE))
  if (nrow(hits) > 0) {
    cat("Alias '", alias, "' found in", nrow(hits), "probes:\n", sep = "")
    print(hits)
    cat("\n")
  } else {
    cat("Alias '", alias, "' NOT found\n\n", sep = "")
  }
}

# 3. Check if MSRB1 is in our gene-level matrix
cat("=== Check gene-level expression matrix ===\n")
gse <- readRDS("data/raw/GSE32707_raw.rds")
expr_data <- log2(exprs(gse[[1]]) + 1)

# Check if the MSRB1/SEPX1 probe exists in the raw expression data
all_aliases <- unlist(lapply(aliases, function(a) {
  grepl(a, annot$Symbol, ignore.case = TRUE)
}))
probes_of_interest <- annot$ID[all_aliases]
cat("Probes matching any alias:", length(probes_of_interest), "\n")
cat("Probe IDs:\n")
print(probes_of_interest)

# Check if any of these probes exist in the expression matrix
cat("\n=== Probe presence in expression matrix ===\n")
for (p in probes_of_interest) {
  cat(p, "-> In expr matrix?", p %in% rownames(expr_data), "\n")
}

# 4. If MSRB1 IS present, check its logFC
if (any(probes_of_interest %in% rownames(expr_data))) {
  cat("\n=== MSRB1 expression values by group ===\n")
  valid_probes <- probes_of_interest[probes_of_interest %in% rownames(expr_data)]
  
  pheno_data <- pData(gse[[1]])
  group <- rep(NA, nrow(pheno_data))
  group[grepl("untreated", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "Control"
  group[grepl("Sepsis", pheno_data$source_name_ch1, ignore.case = TRUE)]   <- "Sepsis"
  group[grepl("se/ARDS", pheno_data$source_name_ch1, ignore.case = TRUE)]  <- "ARDS"
  
  for (p in valid_probes) {
    cat("\n--- Probe:", p, "---\n")
    cat("  Control mean:", round(mean(expr_data[p, group == "Control"], na.rm = TRUE), 3), "\n")
    cat("  Sepsis mean: ", round(mean(expr_data[p, group == "Sepsis"],  na.rm = TRUE), 3), "\n")
    cat("  ARDS mean:   ", round(mean(expr_data[p, group == "ARDS"],    na.rm = TRUE), 3), "\n")
    
    # Manual logFC calculation (ARDS vs Control)
    logfc_manual <- mean(expr_data[p, group == "ARDS"], na.rm = TRUE) - 
      mean(expr_data[p, group == "Control"], na.rm = TRUE)
    cat("  Manual logFC (ARDS vs Control):", round(logfc_manual, 3), "\n")
  }
} else {
  cat("\nMSRB1 probe exists in annotation but NOT in expression matrix!\n")
  cat("This suggests the probe was filtered out during the array pre-processing.\n")
}