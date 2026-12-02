# Script: 14_download_promoters.R
# Purpose: Download promoter sequences from UCSC REST API
# Fix: Use sprintf("%d") to avoid scientific notation in URLs

library(jsonlite)

cat("========================================\n")
cat("UCSC Promoter Download (3 genes)\n")
cat("========================================\n\n")

# Clean up old curl file if present
if (file.exists("data/processed/SGK1_promoter.fa")) {
  old_content <- readLines("data/processed/SGK1_promoter.fa", n = 1, warn = FALSE)
  if (grepl("downloadTime", old_content)) {
    cat("Removing old JSON file: SGK1_promoter.fa\n")
    file.remove("data/processed/SGK1_promoter.fa")
  }
}

gene_windows <- list(
  SGK1  = list(chrom = "chr6",  start = 134000000L, end = 134400000L, symbol = "SGK1"),
  DYSF  = list(chrom = "chr2",  start = 71400000L,  end = 71700000L,  symbol = "DYSF"),
  MSRB1 = list(chrom = "chr16", start = 1800000L,   end = 2100000L,   symbol = c("MSRB1", "SEPX1"))
)

download_promoter <- function(gene, info, upstream = 2000) {
  cat("\n=== Processing:", gene, "===\n")
  
  # CRITICAL FIX: sprintf("%d") forces integer formatting (no scientific notation)
  track_url <- sprintf(
    "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=refGene;chrom=%s;start=%d;end=%d",
    info$chrom, as.integer(info$start), as.integer(info$end)
  )
  cat("  URL:", track_url, "\n")
  
  track_data <- tryCatch(fromJSON(track_url, simplifyVector = TRUE),
                         error = function(e) { cat("  [ERROR]", e$message, "\n"); NULL })
  
  if (is.null(track_data) || is.null(track_data$refGene) ||
      length(track_data$refGene) == 0) {
    cat("  [FAIL] No refGene data returned\n")
    return(FALSE)
  }
  
  refgene_df <- as.data.frame(track_data$refGene, stringsAsFactors = FALSE)
  cat("  refGene entries in window:", nrow(refgene_df), "\n")
  
  gene_row <- refgene_df[refgene_df$name2 %in% info$symbol, ]
  
  if (nrow(gene_row) == 0) {
    cat("  [FAIL] Gene not found. Available symbols (first 20):\n")
    print(head(unique(refgene_df$name2), 20))
    return(FALSE)
  }
  
  gene_row <- gene_row[1, ]
  strand   <- as.character(gene_row$strand)
  tx_start <- as.integer(gene_row$txStart)
  tx_end   <- as.integer(gene_row$txEnd)
  cat("  Found:", gene_row$name2, "| TSS:", tx_start, "| Strand:", strand, "\n")
  
  if (strand == "+") {
    prom_start <- max(0L, tx_start - upstream)
    prom_end   <- tx_start
  } else {
    prom_start <- tx_end
    prom_end   <- tx_end + upstream
  }
  cat("  Promoter:", info$chrom, ":", prom_start, "-", prom_end,
      "(", prom_end - prom_start, "bp )\n")
  
  # CRITICAL FIX: sprintf("%d") for sequence URL too
  seq_url <- sprintf(
    "https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=%s;start=%d;end=%d",
    info$chrom, as.integer(prom_start), as.integer(prom_end)
  )
  
  seq_data <- tryCatch(fromJSON(seq_url, simplifyVector = TRUE),
                       error = function(e) { cat("  [ERROR]", e$message, "\n"); NULL })
  
  if (is.null(seq_data) || is.null(seq_data$dna)) {
    cat("  [FAIL] Sequence download failed\n")
    return(FALSE)
  }
  
  dna <- seq_data$dna
  cat("  Sequence length:", nchar(dna), "bp\n")
  
  dna_lines <- paste(substring(dna, seq(1, nchar(dna), 60),
                               seq(60, nchar(dna), 60)), collapse = "\n")
  header <- paste0(">", gene, " range=", info$chrom, ":", prom_start, "-",
                   prom_end, " strand=", strand)
  output_fa <- paste0("data/processed/", gene, "_promoter.fa")
  writeLines(c(header, dna_lines), output_fa)
  cat("  [OK] Saved:", output_fa, "\n")
  return(TRUE)
}

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

results <- list()
for (gene in names(gene_windows)) {
  results[[gene]] <- download_promoter(gene, gene_windows[[gene]])
}

cat("\n========================================\n")
cat("=== SUMMARY ===\n")
cat("========================================\n")
for (g in names(results)) {
  cat(sprintf("  %-6s : %s\n", g, ifelse(isTRUE(results[[g]]), "OK", "FAILED")))
}

cat("\n=== File sizes ===\n")
for (g in names(gene_windows)) {
  f <- paste0("data/processed/", g, "_promoter.fa")
  if (file.exists(f)) {
    cat(sprintf("  %s : %d bytes\n", f, file.info(f)$size))
    cat("    Header:", readLines(f, n = 1, warn = FALSE), "\n")
  }
}

cat("\nDone!\n")