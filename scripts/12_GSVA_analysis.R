# Script: 12_GSVA_analysis.R
# Purpose: GSVA pathway activity analysis (Supplements S1, S2)
# Reproduces: Pathway enrichment comparison Control vs Sepsis vs ARDS
# Reference: Li et al. 2023, Supplementary Figures S1, S2

# --- Package check ---
for (pkg in c("GSVA", "limma", "pheatmap", "ggplot2", "dplyr", "reshape2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg %in% c("GSVA", "limma")) BiocManager::install(pkg) else install.packages(pkg)
  }
}

library(GSVA)
library(limma)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(reshape2)

cat("========================================\n")
cat("GSVA Pathway Activity Analysis\n")
cat("========================================\n\n")

# === PART 1: LOAD DATA ===
wgcna_input <- readRDS("data/processed/wgcna_input.rds")
gene_expr   <- wgcna_input$gene_expr
group       <- wgcna_input$group
cat("Expression matrix:", nrow(gene_expr), "genes x", ncol(gene_expr), "samples\n")

# === PART 2: BUILD KEGG PATHWAY GENE SETS ===
# Use MSigDB C2 KEGG gene sets (or a curated list of immune/metabolism pathways)
# We'll use a focused list based on paper's findings (immune + metabolism pathways)

kegg_pathways <- list(
  # Immune signaling (paper: significantly HIGHER in sepsis/ARDS)
  "Cytokine-cytokine receptor interaction" = c("IL1B", "IL1R1", "IL6", "IL6R", "TNF",
                                               "TNFRSF1A", "CXCL8", "CXCR1", "CXCR2", "CCL2", "CCR2", "IFNG", "IFNGR1"),
  "Toll-like receptor signaling" = c("TLR2", "TLR4", "TLR5", "TLR8", "MYD88",
                                     "TIRAP", "TICAM1", "IRAK1", "IRAK4", "TRAF6", "NFKB1", "MAPK1"),
  "JAK-STAT signaling" = c("JAK1", "JAK2", "STAT1", "STAT2", "STAT3", "STAT5A",
                           "STAT6", "IL2RA", "IL2RB", "IL4R", "IL6ST", "IFNAR1"),
  "NK cell mediated cytotoxicity" = c("KLRD1", "KLRK1", "NKG7", "GNLY", "PRF1",
                                      "GZMA", "GZMB", "FASLG", "IFNG", "NCR1"),
  "Cytosolic DNA sensing pathway" = c("CGAS", "TMEM173", "TBK1", "IRF3", "IRF7",
                                      "IFNB1", "IL1B", "CXCL10"),
  "Primary immunodeficiency" = c("CD40LG", "CD40", "CD3D", "CD3E", "CD8A", "CD8B",
                                 "ZAP70", "LCK", "ITK", "BTK", "CD19", "MS4A1"),
  "Systemic lupus erythematosus" = c("C1QA", "C1QB", "C1QC", "C2", "C3", "C4A",
                                     "C4B", "HLA-DRA", "HLA-DRB1", "FCGR3A", "FCGR3B"),
  "Adipocytokine signaling" = c("ADIPOQ", "ADIPOR1", "ADIPOR2", "LEP", "LEPR",
                                "PPARA", "PPARG", "TNF", "IL6", "SOCS3"),
  "Type II diabetes mellitus" = c("INS", "INSR", "IRS1", "IRS2", "PIK3CA",
                                  "AKT1", "AKT2", "SLC2A4", "TNF", "IL6"),
  "Nitrogen metabolism" = c("GLS", "GLUL", "GOT1", "GOT2", "GLUD1", "GLUD2",
                            "CAD", "CPS1", "OTC", "ASS1"),
  
  # Metabolism (paper: significantly LOWER in sepsis/ARDS)
  "TGF beta signaling" = c("TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2",
                           "SMAD2", "SMAD3", "SMAD4", "SMAD7", "BMP2", "BMP4"),
  "Arginine and proline metabolism" = c("ARG1", "ARG2", "NOS1", "NOS2", "NOS3",
                                        "ODC1", "PYCR1", "P4HA1", "PRODH", "GLS"),
  "Tryptophan metabolism" = c("IDO1", "IDO2", "TDO2", "KYNU", "KMO", "AFMID",
                              "TPH1", "TPH2", "DDC", "MAOA"),
  "Histidine metabolism" = c("HAL", "HDC", "HNMT", "MAOA", "MAOB", "ALDH7A1",
                             "AMDHD1", "FTCD", "UROC1"),
  "Lysine degradation" = c("AASS", "PIPOX", "GCDH", "PLOD1", "PLOD2",
                           "KMT2A", "KMT2B", "KDM1A", "KDM5A", "KDM5B"),
  "Butanoate metabolism" = c("BDH1", "BDH2", "ACAT1", "ACAT2", "HMGCL",
                             "HMGCS1", "HMGCS2", "OXCT1", "OXCT2"),
  "Glycosylphosphatidylinositol anchor biosynthesis" = c("PIGA", "PIGB", "PIGC",
                                                         "PIGF", "PIGG", "PIGH", "PIGK", "PIGL", "PIGM"),
  "Spliceosome" = c("SNRNP70", "SNRPA", "SNRPB", "SNRPD1", "SNRPD2", "SNRPD3",
                    "SNRPE", "SNRPF", "SNRPG", "U2AF1"),
  "Basal transcription factors" = c("TBP", "TAF1", "TAF2", "TAF4", "GTF2A1",
                                    "GTF2B", "GTF2E1", "GTF2F1", "GTF2H1", "GTF3A")
)

# Filter to genes present in data
kegg_pathways <- lapply(kegg_pathways, function(x) intersect(x, rownames(gene_expr)))
present <- sapply(kegg_pathways, length) >= 3  # Minimum 3 genes
kegg_pathways <- kegg_pathways[present]

cat("Pathways with ≥3 genes present:", length(kegg_pathways), "\n")

# === PART 3: RUN GSVA ===
cat("\n=== Running GSVA ===\n")
gsva_param <- gsvaParam(gene_expr, kegg_pathways,
                        kcdf = "Gaussian", minSize = 3, maxSize = 500)
gsva_scores <- gsva(gsva_param, verbose = FALSE)

cat("GSVA scores matrix:", nrow(gsva_scores), "pathways x",
    ncol(gsva_scores), "samples\n")

# === PART 4: DIFFERENTIAL PATHWAY ACTIVITY (limma) ===
cat("\n=== Differential pathway activity (limma) ===\n")

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit <- lmFit(gsva_scores, design)
contrast_matrix <- makeContrasts(
  Sepsis_vs_Control = Sepsis - Control,
  ARDS_vs_Control   = ARDS - Control,
  levels = design
)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

deg_sepsis <- topTable(fit2, coef = "Sepsis_vs_Control", number = Inf)
deg_ards   <- topTable(fit2, coef = "ARDS_vs_Control",   number = Inf)

cat("\nSignificant pathways (p < 0.05):\n")
cat("Sepsis vs Control:", sum(deg_sepsis$P.Value < 0.05), "/", nrow(deg_sepsis), "\n")
cat("ARDS vs Control:  ", sum(deg_ards$P.Value < 0.05), "/", nrow(deg_ards), "\n")

# === PART 5: FIGURE S1 — Pathway comparison per group ===
cat("\n=== Generating Figure S1 (pathway activity by group) ===\n")

# Compare groups for specific paper-reported pathways
paper_pathways <- c(
  "Cytokine-cytokine receptor interaction",
  "Toll-like receptor signaling",
  "JAK-STAT signaling",
  "NK cell mediated cytotoxicity",
  "TGF beta signaling",
  "Arginine and proline metabolism",
  "Tryptophan metabolism"
)
paper_pathways <- intersect(paper_pathways, rownames(gsva_scores))

# Build long-format data
df_plot <- melt(gsva_scores[paper_pathways, , drop = FALSE])
colnames(df_plot) <- c("Pathway", "Sample", "Activity")
df_plot$Group <- factor(group[match(df_plot$Sample, colnames(gene_expr))],
                        levels = c("Control", "Sepsis", "ARDS"))

p_s1 <- ggplot(df_plot, aes(x = Group, y = Activity, fill = Group)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  facet_wrap(~ Pathway, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("Control" = "#4DAF4A",
                               "Sepsis" = "#FF7F00",
                               "ARDS" = "#E41A1C")) +
  theme_bw(base_size = 10) +
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        strip.text = element_text(size = 8)) +
  labs(title = "Pathway Activity (GSVA) — Control vs Sepsis vs ARDS",
       x = NULL, y = "GSVA Activity Score")

ggsave("results/figures/FigS1_Pathway_Activity.png", p_s1,
       width = 14, height = 8, dpi = 200)
cat("Figure S1 saved\n")

# === PART 6: HEATMAP (heatmap of all pathways) ===
cat("\n=== Generating pathway heatmap ===\n")

png("results/figures/FigS2_Pathway_Heatmap.png",
    width = 2400, height = 1800, res = 200)
pheatmap(gsva_scores,
         annotation_col = data.frame(Group = group,
                                     row.names = colnames(gsva_scores)),
         annotation_colors = list(Group = c("Control" = "#4DAF4A",
                                            "Sepsis" = "#FF7F00",
                                            "ARDS" = "#E41A1C")),
         show_colnames = FALSE,
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         fontsize_row = 8,
         main = "GSVA Pathway Activity Heatmap")
dev.off()
cat("Figure S2 saved\n")

# === PART 7: PAPER'S KEY PATHWAY DIRECTIONAL CHECK ===
cat("\n=== Paper's key pathways (direction check) ===\n")
cat("Paper expects: immune pathways HIGHER in sepsis/ARDS, metabolism LOWER\n\n")

for (pw in paper_pathways) {
  s <- tapply(gsva_scores[pw, ],
              group[match(colnames(gsva_scores), colnames(gene_expr))],
              mean)
  cat(sprintf("  %-40s | Control: %+.3f | Sepsis: %+.3f | ARDS: %+.3f\n",
              substr(pw, 1, 40), s["Control"], s["Sepsis"], s["ARDS"]))
}

# === PART 8: SAVE ===
write.csv(gsva_scores, "results/tables/gsva_pathway_scores.csv")
write.csv(deg_sepsis, "results/tables/GSVA_Sepsis_vs_Control.csv")
write.csv(deg_ards,   "results/tables/GSVA_ARDS_vs_Control.csv")

cat("\n=== GSVA COMPLETE ===\n")
cat("Saved:\n")
cat("  results/figures/FigS1_Pathway_Activity.png\n")
cat("  results/figures/FigS2_Pathway_Heatmap.png\n")
cat("  results/tables/gsva_pathway_scores.csv\n")
cat("  results/tables/GSVA_Sepsis_vs_Control.csv\n")
cat("  results/tables/GSVA_ARDS_vs_Control.csv\n")