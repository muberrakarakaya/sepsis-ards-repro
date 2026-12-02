# Script: 11_immune_infiltration.R
# Purpose: ssGSEA immune cell infiltration analysis
# Reproduces: Figures 2A (boxplot) and 2B (correlation heatmap)
# Reference: Li et al. 2023
# Method: GSVA::gsva with ssgsea method and Charoentong-style 28 immune cell markers

# --- Package check ---
for (pkg in c("GSVA", "pheatmap", "corrplot", "reshape2", "ggplot2", "dplyr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg == "GSVA") BiocManager::install(pkg) else install.packages(pkg)
  }
}

library(GSVA)
library(pheatmap)
library(corrplot)
library(reshape2)
library(ggplot2)
library(dplyr)

cat("========================================\n")
cat("Immune Cell Infiltration (ssGSEA)\n")
cat("========================================\n\n")

# === PART 1: LOAD DATA ===
wgcna_input <- readRDS("data/processed/wgcna_input.rds")
gene_expr   <- wgcna_input$gene_expr
group       <- wgcna_input$group
cat("Expression matrix:", nrow(gene_expr), "genes x", ncol(gene_expr), "samples\n")

# === PART 2: DEFINE 28 IMMUNE CELL MARKER SETS ===
# Charoentong et al. (2017) Cell Reports, abbreviated marker lists
immune_cell_markers <- list(
  "Activated B cell"          = c("CD79A", "CD79B", "CD19", "MS4A1"),
  "Activated CD4 T cell"      = c("CD4", "CD40LG", "IL2RA"),
  "Activated CD8 T cell"      = c("CD8A", "CD8B", "GZMB", "PRF1"),
  "Activated dendritic cell"  = c("CD83", "CCR7", "LAMP3"),
  "CD56bright NK cell"        = c("NCAM1", "KLRK1", "GZMK"),
  "CD56dim NK cell"           = c("NCAM1", "FGFBP2", "SPON2"),
  "Central memory CD4 T cell" = c("CD4", "CCR7", "SELL"),
  "Central memory CD8 T cell" = c("CD8A", "CCR7", "SELL"),
  "Effector memory CD4 T cell"= c("CD4", "CCR5", "GZMA"),
  "Effector memory CD8 T cell"= c("CD8A", "GZMK", "CCL5"),
  "Eosinophil"                = c("PRG2", "PRG3", "EPX", "RNASE2"),
  "Gamma delta T cell"        = c("TRGC1", "TRGC2", "TRDC"),
  "Immature B cell"           = c("MS4A1", "CD19", "IGHM"),
  "Immature dendritic cell"   = c("CD1A", "CD1B", "CD1C"),
  "Macrophage"                = c("CD68", "CD163", "CSF1R", "MRC1"),
  "Mast cell"                 = c("TPSAB1", "TPSB2", "CPA3", "MS4A2"),
  "MDSC"                      = c("S100A8", "S100A9", "ITGAM"),
  "Memory B cell"             = c("CD27", "MS4A1", "CD19"),
  "Monocyte"                  = c("CD14", "LYZ", "FCN1", "S100A12"),
  "NK T cell"                 = c("CD3D", "CD3E", "KLRK1"),
  "NK cell"                   = c("KLRD1", "KLRF1", "NKG7"),
  "Neutrophil"                = c("FCGR3B", "CSF3R", "CXCR2", "ELANE"),
  "Plasmacytoid dendritic cell" = c("IL3RA", "GZMB", "IRF7"),
  "Regulatory T cell"         = c("FOXP3", "IL2RA", "CTLA4"),
  "T follicular helper cell"  = c("CXCR5", "BCL6", "IL21"),
  "Type 1 T helper cell"      = c("TBX21", "IFNG", "CXCR3"),
  "Type 17 T helper cell"     = c("RORC", "IL17A", "CCR6"),
  "Type 2 T helper cell"      = c("GATA3", "IL4", "IL5", "IL13")
)

# Filter to genes present in data
immune_cell_markers <- lapply(immune_cell_markers,
                              function(x) intersect(x, rownames(gene_expr)))
present <- sapply(immune_cell_markers, length) > 0
immune_cell_markers <- immune_cell_markers[present]

cat("Cell types with markers present:", length(immune_cell_markers), "/ 28\n")
cat("Marker coverage:\n")
print(sapply(immune_cell_markers, length))

# === PART 3: RUN ssGSEA ===
cat("\n=== Running ssGSEA ===\n")
ssgsea_param <- ssgseaParam(gene_expr, immune_cell_markers, normalize = TRUE)
ssgsea_scores <- gsva(ssgsea_param, verbose = FALSE)

cat("Scores matrix:", nrow(ssgsea_scores), "cell types x",
    ncol(ssgsea_scores), "samples\n")

# === PART 4: FIGURE 2A — Boxplot ===
cat("\n=== Generating Figure 2A (immune infiltration boxplot) ===\n")

df_long <- melt(t(ssgsea_scores))
colnames(df_long) <- c("Sample", "CellType", "Score")
sample_to_group <- setNames(group, colnames(gene_expr))
df_long$Group <- as.character(sample_to_group[as.character(df_long$Sample)])
df_long$Group <- factor(df_long$Group, levels = c("Control", "Sepsis", "ARDS"))

# Order cell types by median ARDS score
cell_order <- df_long %>%
  filter(Group == "ARDS") %>%
  group_by(CellType) %>%
  summarise(median_score = median(Score)) %>%
  arrange(median_score) %>%
  pull(CellType)
df_long$CellType <- factor(df_long$CellType, levels = cell_order)

p2a <- ggplot(df_long, aes(x = CellType, y = Score, fill = Group)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.8) +
  scale_fill_manual(values = c("Control" = "#4DAF4A",
                               "Sepsis" = "#FF7F00",
                               "ARDS" = "#E41A1C")) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        legend.position = "top",
        plot.title = element_text(hjust = 0.5, face = "bold")) +
  labs(title = "Immune Cell Infiltration (ssGSEA)",
       x = NULL, y = "ssGSEA Score")

ggsave("results/figures/Fig2A_Immune_Infiltration.png", p2a,
       width = 14, height = 6, dpi = 200)
cat("Figure 2A saved\n")

# === PART 5: FIGURE 2B — Correlation Heatmap ===
cat("\n=== Generating Figure 2B (correlation heatmap) ===\n")

cor_mat <- cor(t(ssgsea_scores), method = "spearman")

png("results/figures/Fig2B_Immune_Correlation.png",
    width = 2200, height = 2000, res = 200)
corrplot(cor_mat,
         method = "color",
         type = "upper",
         tl.cex = 0.7,
         tl.col = "black",
         tl.srt = 45,
         col = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(200),
         mar = c(0, 0, 2, 0),
         title = "Immune Cell Correlation (Spearman)")
dev.off()
cat("Figure 2B saved\n")

# === PART 6: SAVE SCORES ===
write.csv(ssgsea_scores,
          "results/tables/ssgsea_immune_scores.csv")

# Key cell type summary
cat("\n=== Key immune cells (paper's Fig 2A) ===\n")
key_cells <- c("Macrophage", "Monocyte", "Neutrophil", "MDSC")
for (ct in key_cells) {
  if (ct %in% rownames(ssgsea_scores)) {
    groups_for_samples <- sample_to_group[colnames(ssgsea_scores)]
    means <- tapply(ssgsea_scores[ct, ], groups_for_samples, mean, na.rm = TRUE)
    cat(sprintf("  %-12s | Control: %.3f | Sepsis: %.3f | ARDS: %.3f\n",
                ct, means["Control"], means["Sepsis"], means["ARDS"]))
  }
}
cat("\n(Paper found macrophage/monocyte/neutrophil/MDSC elevated in ARDS)\n")

cat("\n=== COMPLETE ===\n")
cat("Saved:\n")
cat("  results/figures/Fig2A_Immune_Infiltration.png\n")
cat("  results/figures/Fig2B_Immune_Correlation.png\n")
cat("  results/tables/ssgsea_immune_scores.csv\n")