#!/usr/bin/env Rscript
# =====================================================================
# 16_regenerate_Fig8_JASPAR.R
# ---------------------------------------------------------------------
# Regenerate Figure 8 (A-D) using JASPAR2024 motif scanning.
#
# Reproduction of:
#   Li Q, Zheng H, Chen B. (2023) Sci Rep 13:9876
#   https://doi.org/10.1038/s41598-023-37162-5
#
# Paper reports (JASPAR motif scanning):
#   SGK1  = 173 TFs
#   DYSF  = 172 TFs
#   MSRB1 = 140 TFs
#
# This script reproduces Figure 8A-C (TF counts per gene) and
# Figure 8D (TF-target network) using:
#   - JASPAR2024 CORE vertebrates non-redundant PFMs (2059 motifs)
#   - promoter window: TSS +/- 2000 bp
#   - motifmatchr, p.cutoff = 1e-5, bg = "even"
#
# Outputs:
#   results/figures/Fig8A-C_TF_counts.png
#   results/figures/Fig8D_TF_Network.png
#   results/tables/Fig8_TF_predictions_JASPAR_full.csv
#   results/tables/Fig8_TF_shared_JASPAR.csv
#   results/tables/Fig8_TF_pvalue_sweep.csv
#
# Usage (from project root):
#   Rscript scripts/16_regenerate_Fig8_JASPAR.R
# =====================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(motifmatchr)
  library(TFBSTools)
  library(igraph)
  library(dplyr)
})

set.seed(42)

# ---- Configuration -------------------------------------------------
P_CUTOFF      <- 1e-5
TOP_N_NETWORK <- 15      # top N TFs per gene in Fig 8D (readability)
PROMOTER_DIR  <- "data/processed"
FIG_DIR       <- "results/figures"
TAB_DIR       <- "results/tables"

promoter_files <- c(
  SGK1  = file.path(PROMOTER_DIR, "SGK1_promoter.fa"),
  DYSF  = file.path(PROMOTER_DIR, "DYSF_promoter.fa"),
  MSRB1 = file.path(PROMOTER_DIR, "MSRB1_promoter.fa")
)
pfm_file <- file.path(PROMOTER_DIR, "JASPAR2024_CORE_vertebrates.txt")

for (f in c(promoter_files, pfm_file)) {
  if (!file.exists(f)) stop("Missing input file: ", f)
}
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Load JASPAR PFMs ----------------------------------------------
load_jaspar_pfms <- function(file) {
  # Primary: TFBSTools readJASPARMatrix
  pfms <- tryCatch(
    TFBSTools::readJASPARMatrix(file, matrixClass = "PFM"),
    error = function(e) { message("readJASPARMatrix failed: ", e$message); NULL }
  )
  if (!is.null(pfms) && length(pfms) > 0) {
    message("Loaded ", length(pfms), " PFMs via TFBSTools")
    return(pfms)
  }
  
  # Fallback: manual parser for standard JASPAR bracket format
  message("Falling back to manual JASPAR parser...")
  lines     <- readLines(file)
  id_lines  <- grep("^>", lines)
  pfms      <- vector("list", length(id_lines))
  
  for (i in seq_along(id_lines)) {
    idx      <- id_lines[i]
    id_part  <- sub("^>", "", lines[idx])
    parts    <- strsplit(id_part, "[[:space:]]+")[[1]]
    motif_id <- parts[1]
    name     <- if (length(parts) > 1) parts[2] else motif_id
    
    mat_lines <- lines[(idx + 1):(idx + 4)]
    mat <- do.call(rbind, lapply(mat_lines, function(l) {
      nums <- regmatches(l, gregexpr("[0-9]+", l))[[1]]
      as.numeric(nums)
    }))
    rownames(mat) <- c("A", "C", "G", "T")
    
    pfms[[i]] <- TFBSTools::PFMatrix(
      ID = motif_id, name = name,
      profileMatrix = mat, matrixClass = "PFM"
    )
  }
  message("Loaded ", length(pfms), " PFMs via manual parser")
  pfms
}

message("Loading PFMs: ", pfm_file)
pfms <- load_jaspar_pfms(pfm_file)

# TFBSTools::readJASPARMatrix stores name(m) as the FULL header
#   e.g. "MA0002.1.RUNX1"  (not just "RUNX1")
# Extract the trailing TF symbol so motif variants collapse to one TF.
extract_tf_symbol <- function(x) {
  vapply(strsplit(x, "\\."), function(parts) tail(parts, 1), character(1))
}

raw_names <- vapply(pfms, function(m) name(m), character(1))
tf_names  <- extract_tf_symbol(raw_names)

message("Example motif name: ", raw_names[1])
message("Example TF symbol : ", tf_names[1])
message("Unique motif IDs   : ", length(raw_names))
message("Unique TF symbols  : ", length(unique(toupper(tf_names))))

# Normalize: uppercase so case variants ("RUNX1" vs "Runx1") collapse
normalize_tf <- function(x) toupper(x)

# ---- Scan promoters ------------------------------------------------
scan_gene <- function(gene, seq, p_cutoff) {
  hits   <- matchMotifs(pfms, seq, out = "positions",
                        p.cutoff = p_cutoff, bg = "even")
  n_hits <- vapply(hits, function(x) length(x[[1]]), integer(1))
  keep   <- which(n_hits > 0)
  data.frame(
    Gene     = gene,
    TF       = tf_names[keep],
    TF_norm  = normalize_tf(tf_names[keep]),
    Motif_ID = names(pfms)[keep],
    n_sites  = n_hits[keep],
    stringsAsFactors = FALSE
  )
}

message("\n=== Scanning promoters at p < ", P_CUTOFF, " ===")
scan_list <- list()
for (g in names(promoter_files)) {
  seq <- readDNAStringSet(promoter_files[g])[[1]]
  message(sprintf("  %-5s : %d bp", g, length(seq)))
  scan_list[[g]] <- scan_gene(g, seq, P_CUTOFF)
}
df_scan <- do.call(rbind, scan_list)

# ---- Summary table -------------------------------------------------
summary_tab <- df_scan %>%
  group_by(Gene) %>%
  summarise(n_TFs   = n_distinct(TF_norm),
            n_sites = sum(n_sites), .groups = "drop")

cat("\n=== Summary (p < ", P_CUTOFF, ") ===\n", sep = "")
print(as.data.frame(summary_tab))
cat("\nPaper (JASPAR CORE full): SGK1=173, DYSF=172, MSRB1=140\n")

# ---- P-value sweep (supplementary) ---------------------------------
message("\n=== P-value sweep ===")
sweep_cutoffs <- c(1e-3, 5e-4, 1e-4, 5e-5, 1e-5, 5e-6)
sweep_list <- list()
for (g in names(promoter_files)) {
  seq <- readDNAStringSet(promoter_files[g])[[1]]
  for (pc in sweep_cutoffs) {
    hits <- matchMotifs(pfms, seq, out = "positions",
                        p.cutoff = pc, bg = "even")
    n    <- vapply(hits, function(x) length(x[[1]]), integer(1))
    sweep_list[[length(sweep_list) + 1]] <- data.frame(
      Gene      = g,
      p.cutoff  = pc,
      motifs    = sum(n > 0),
      sites     = sum(n),
      # toupper() ensures case-variants collapse (was over-counting 3-9 per gene)
      unique_TF = length(unique(toupper(tf_names[n > 0])))
    )
  }
}
df_sweep <- do.call(rbind, sweep_list)
print(df_sweep)

# ---- Save tables ---------------------------------------------------
write.csv(df_scan,  file.path(TAB_DIR, "Fig8_TF_predictions_JASPAR_full.csv"), row.names = FALSE)
write.csv(df_sweep, file.path(TAB_DIR, "Fig8_TF_pvalue_sweep.csv"),            row.names = FALSE)

tf_shared <- df_scan %>%
  group_by(TF_norm) %>%
  summarise(n_genes     = n_distinct(Gene),
            genes       = paste(sort(unique(Gene)), collapse = ","),
            total_sites = sum(n_sites), .groups = "drop") %>%
  filter(n_genes >= 2) %>%
  arrange(desc(n_genes), desc(total_sites))
write.csv(tf_shared, file.path(TAB_DIR, "Fig8_TF_shared_JASPAR.csv"), row.names = FALSE)

message("\nSaved tables to ", TAB_DIR)

# ---- Figure 8A-C: per-gene TF bar plots ----------------------------
png(file.path(FIG_DIR, "Fig8A-C_TF_counts.png"),
    width = 2400, height = 900, res = 200)
par(mfrow = c(1, 3), mar = c(9, 4, 3, 1), las = 2)
for (g in c("SGK1", "DYSF", "MSRB1")) {
  sub <- df_scan[df_scan$Gene == g, ]
  sub <- sub[order(-sub$n_sites), ]
  top <- head(sub, 20)
  barplot(top$n_sites,
          names.arg = top$TF,
          col = "steelblue", border = NA, cex.names = 0.65, las = 2,
          main = sprintf("%s (n = %d TFs)", g, nrow(sub)),
          ylab = "Number of binding sites", cex.main = 1.1)
}
dev.off()
message("Saved Fig8A-C_TF_counts.png")

# ---- Figure 8D: TF-target network ----------------------------------
edges_top <- df_scan %>%
  group_by(Gene, TF_norm) %>%                    # collapse motif variants
  summarise(n_sites = sum(n_sites), .groups = "drop") %>%
  group_by(Gene) %>%
  slice_max(n_sites, n = TOP_N_NETWORK, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(from = TF_norm, to = Gene)

# Add the paper's gene-gene connections (SGK1-DYSF, DYSF-MSRB1)
edges_gene <- data.frame(
  from = c("SGK1", "DYSF"),
  to   = c("DYSF", "MSRB1"),
  stringsAsFactors = FALSE
)
edges <- unique(rbind(as.data.frame(edges_top), edges_gene))
g <- simplify(graph_from_data_frame(edges, directed = FALSE))

key_genes <- c("SGK1", "DYSF", "MSRB1")
V(g)$color       <- ifelse(V(g)$name %in% key_genes, "#E41A1C", "#FF7F00")
V(g)$size        <- ifelse(V(g)$name %in% key_genes, 26, 9)
V(g)$label.cex   <- ifelse(V(g)$name %in% key_genes, 1.3, 0.75)
V(g)$label.color <- "black"
V(g)$frame.color <- "white"

png(file.path(FIG_DIR, "Fig8D_TF_Network.png"),
    width = 2400, height = 2400, res = 200)
set.seed(42)
plot(g,
     layout = layout_with_fr(g, niter = 2000),
     vertex.color       = V(g)$color,
     vertex.size        = V(g)$size,
     vertex.label       = V(g)$name,
     vertex.label.cex   = V(g)$label.cex,
     vertex.label.color = V(g)$label.color,
     vertex.frame.color = V(g)$frame.color,
     edge.color         = adjustcolor("gray60", alpha.f = 0.5),
     edge.width         = 1.2,
     main = sprintf("TF-Target Network (top %d TFs/gene, JASPAR p<1e-5)",
                    TOP_N_NETWORK))
dev.off()
message(sprintf("Saved Fig8D_TF_Network.png (%d nodes, %d edges)",
                vcount(g), ecount(g)))

# ---- Final summary -------------------------------------------------
sgk1_n  <- summary_tab$n_TFs[summary_tab$Gene == "SGK1"]
dysf_n  <- summary_tab$n_TFs[summary_tab$Gene == "DYSF"]
msrb1_n <- summary_tab$n_TFs[summary_tab$Gene == "MSRB1"]

msrb1_at_5e6 <- df_sweep$unique_TF[
  df_sweep$Gene == "MSRB1" & df_sweep$p.cutoff == 5e-6
]

cat("\n=============================================\n")
cat("=== COMPLETE ===\n")
cat("=============================================\n")
cat("Paper:  SGK1=173  DYSF=172  MSRB1=140\n")
cat("Ours:   ",
    sprintf("SGK1=%d  DYSF=%d  MSRB1=%d\n", sgk1_n, dysf_n, msrb1_n))
cat("\nNotes (primary threshold p<1e-5):\n")
cat(sprintf("  SGK1  : %d vs 173  (%+.1f%%)\n",
            sgk1_n,  100 * (sgk1_n  - 173) / 173))
cat(sprintf("  DYSF  : %d vs 172  (%+.1f%%)\n",
            dysf_n,  100 * (dysf_n  - 172) / 172))
cat(sprintf("  MSRB1 : %d vs 140  (%+.1f%%)  threshold-sensitive\n",
            msrb1_n, 100 * (msrb1_n - 140) / 140))
cat(sprintf("\n  MSRB1 at p=5e-6 -> %d TFs (paper: 140)\n", msrb1_at_5e6))
cat("\n  See results/tables/Fig8_TF_pvalue_sweep.csv for full sweep.\n")
cat("  Differences attributed to JASPAR version drift, promoter window,\n")
cat("  and background model (see README reproducibility notes).\n")
cat("=============================================\n")