# Script: 06_GO_KEGG.R
# Purpose: Reproduce Figure 1D (GO enrichment) and Figure 1E (KEGG enrichment)
# Based on: Li et al., Scientific Reports 2023
# Input: 438 common DEGs from GSE32707 (Sepsis ∩ ARDS)

# Load packages
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(dplyr)

cat("========================================\n")
cat("GO and KEGG Enrichment Analysis\n")
cat("========================================\n\n")

# 1. Load the common DEG list
cat("Loading common DEG list...\n")
deg_common <- read.csv("results/tables/DEG_list_common.csv")
gene_symbols <- deg_common$Gene
cat("Total DEGs:", length(gene_symbols), "\n")
cat("(Paper uses 325 DEGs; we have", length(gene_symbols), "due to slightly different thresholds)\n\n")

# 2. Convert gene symbols to ENTREZ IDs (required by clusterProfiler)
cat("Converting gene symbols to ENTREZ IDs...\n")
gene_df <- bitr(gene_symbols,
                fromType = "SYMBOL",
                toType   = c("ENTREZID"),
                OrgDb    = org.Hs.eg.db)
cat("Successfully mapped:", nrow(gene_df), "genes\n\n")

entrez_ids <- gene_df$ENTREZID

# 3. GO Enrichment Analysis (Biological Process, Cellular Component, Molecular Function)
cat("=== GO Enrichment Analysis ===\n")

# Biological Process (BP)
cat("Running GO-BP enrichment...\n")
go_bp <- enrichGO(gene          = entrez_ids,
                  OrgDb         = org.Hs.eg.db,
                  ont           = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.05,
                  qvalueCutoff  = 0.2,
                  readable      = TRUE)

# Cellular Component (CC)
cat("Running GO-CC enrichment...\n")
go_cc <- enrichGO(gene          = entrez_ids,
                  OrgDb         = org.Hs.eg.db,
                  ont           = "CC",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.05,
                  qvalueCutoff  = 0.2,
                  readable      = TRUE)

# Molecular Function (MF)
cat("Running GO-MF enrichment...\n")
go_mf <- enrichGO(gene          = entrez_ids,
                  OrgDb         = org.Hs.eg.db,
                  ont           = "MF",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.05,
                  qvalueCutoff  = 0.2,
                  readable      = TRUE)

# Print top 5 for each category (to compare with paper)
cat("\n--- Top 5 GO-BP terms ---\n")
print(head(go_bp@result[, c("Description", "GeneRatio", "p.adjust")], 5))

cat("\n--- Top 5 GO-CC terms ---\n")
print(head(go_cc@result[, c("Description", "GeneRatio", "p.adjust")], 5))

cat("\n--- Top 5 GO-MF terms ---\n")
print(head(go_mf@result[, c("Description", "GeneRatio", "p.adjust")], 5))

# 4. KEGG Pathway Enrichment
cat("\n=== KEGG Pathway Enrichment ===\n")
cat("Running KEGG enrichment (requires internet)...\n")

kegg <- tryCatch({
  enrichKEGG(gene         = entrez_ids,
             organism     = "hsa",  # Homo sapiens
             pvalueCutoff = 0.05,
             pAdjustMethod = "BH",
             qvalueCutoff = 0.2)
}, error = function(e) {
  cat("KEGG enrichment failed (likely internet issue):", e$message, "\n")
  return(NULL)
})

if (!is.null(kegg) && nrow(as.data.frame(kegg)) > 0) {
  kegg <- setReadable(kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  cat("\n--- Top 10 KEGG pathways ---\n")
  print(head(kegg@result[, c("Description", "GeneRatio", "p.adjust")], 10))
}

# 5. Save results as CSV
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
write.csv(as.data.frame(go_bp), "results/tables/GO_BP_results.csv", row.names = FALSE)
write.csv(as.data.frame(go_cc), "results/tables/GO_CC_results.csv", row.names = FALSE)
write.csv(as.data.frame(go_mf), "results/tables/GO_MF_results.csv", row.names = FALSE)
if (!is.null(kegg)) {
  write.csv(as.data.frame(kegg), "results/tables/KEGG_results.csv", row.names = FALSE)
}

# 6. Create Figure 1D: GO enrichment bubble plots (3 panels: BP, CC, MF)
cat("\n=== Generating Figure 1D (GO enrichment) ===\n")

# Function to create a bubble plot for a given GO result
make_go_plot <- function(go_result, title, top_n = 10) {
  df <- as.data.frame(go_result)
  if (nrow(df) == 0) return(NULL)
  
  df <- head(df, top_n)
  df$GeneRatio_num <- sapply(strsplit(df$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  
  p <- ggplot(df, aes(x = GeneRatio_num, y = reorder(Description, GeneRatio_num))) +
    geom_point(aes(size = Count, color = p.adjust)) +
    scale_color_gradient(low = "#E41A1C", high = "#377EB8") +
    labs(title = title,
         x = "GeneRatio",
         y = NULL,
         color = "p.adjust",
         size  = "Count") +
    theme_bw() +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
      axis.text.y      = element_text(size = 9),
      legend.position  = "right",
      panel.grid.minor = element_blank()
    )
  return(p)
}

p_bp <- make_go_plot(go_bp, "BP")
p_cc <- make_go_plot(go_cc, "CC")
p_mf <- make_go_plot(go_mf, "MF")

# Combine 3 panels using patchwork (or gridExtra if patchwork not available)
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
library(patchwork)

if (!is.null(p_bp) & !is.null(p_cc) & !is.null(p_mf)) {
  combined_go <- p_bp / p_cc / p_mf + 
    plot_annotation(title = "GO Enrichment of 438 Common DEGs",
                    theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")))
  
  ggsave("results/figures/Fig1D_GO_Enrichment.png", combined_go,
         width = 8, height = 12, dpi = 300)
  cat("Figure 1D saved!\n")
}

# 7. Create Figure 1E: KEGG enrichment bubble plot
if (!is.null(kegg) && nrow(as.data.frame(kegg)) > 0) {
  cat("Generating Figure 1E (KEGG enrichment)...\n")
  
  kegg_df <- as.data.frame(kegg)
  kegg_df <- head(kegg_df, 15)  # Top 15 pathways
  kegg_df$GeneRatio_num <- sapply(strsplit(kegg_df$GeneRatio, "/"), 
                                  function(x) as.numeric(x[1]) / as.numeric(x[2]))
  
  p_kegg <- ggplot(kegg_df, aes(x = GeneRatio_num, 
                                y = reorder(Description, GeneRatio_num))) +
    geom_point(aes(size = Count, color = p.adjust)) +
    scale_color_gradient(low = "#E41A1C", high = "#377EB8") +
    labs(title = "KEGG Pathway Enrichment",
         x = "GeneRatio",
         y = NULL,
         color = "p.adjust",
         size  = "Count") +
    theme_bw() +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.y     = element_text(size = 10),
      panel.grid.minor = element_blank()
    )
  
  ggsave("results/figures/Fig1E_KEGG_Enrichment.png", p_kegg,
         width = 9, height = 7, dpi = 300)
  cat("Figure 1E saved!\n")
}

# 8. Final summary
cat("\n========================================\n")
cat("=== ALL ENRICHMENT ANALYSES COMPLETE ===\n")
cat("========================================\n")
cat("Files saved:\n")
cat("  results/figures/Fig1D_GO_Enrichment.png\n")
cat("  results/figures/Fig1E_KEGG_Enrichment.png\n")
cat("\nData tables saved:\n")
cat("  results/tables/GO_BP_results.csv\n")
cat("  results/tables/GO_CC_results.csv\n")
cat("  results/tables/GO_MF_results.csv\n")
if (!is.null(kegg)) cat("  results/tables/KEGG_results.csv\n")

# 9. Comparison with paper's findings
cat("\n=== Comparison with paper ===\n")
cat("Paper's top GO-BP: leukocyte migration, ROS metabolic process, myeloid leukocyte activation\n")
cat("Our top GO-BP:\n")
print(head(go_bp@result$Description, 5))

cat("\nPaper's top KEGG: neutrophil extracellular trap formation, osteoclast differentiation, phagosome\n")
if (!is.null(kegg)) {
  cat("Our top KEGG:\n")
  print(head(kegg@result$Description, 5))
}