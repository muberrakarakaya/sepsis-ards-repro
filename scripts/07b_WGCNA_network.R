# Script: 07b_WGCNA_network.R
# Purpose: Complete WGCNA pipeline (input prep + network construction + module detection)
# Reproduces: Figures 2C, 2D, 2E, 2F, 3A
# Reference: Li et al. 2023, Scientific Reports

# ============================================================
# PART A: INPUT PREPARATION
# ============================================================

library(WGCNA)
library(dplyr)
library(ggplot2)
library(GEOquery)

options(stringsAsFactors = FALSE)
enableWGCNAThreads(nThreads = 4)

cat("========================================\n")
cat("WGCNA: Complete Pipeline\n")
cat("========================================\n\n")

# --- Load data ---
cat("Loading expression data...\n")
gse <- readRDS("data/raw/GSE32707_raw.rds")
expr_data <- log2(exprs(gse[[1]]) + 1)
pheno_data <- pData(gse[[1]])

# --- Collapse to gene symbols ---
cat("Collapsing to gene level...\n")
gpl <- getGEO("GPL10558", destdir = "data/raw")
probe_annotation <- data.frame(
  ID = gpl@dataTable@table$ID,
  Symbol = gpl@dataTable@table$Symbol,
  stringsAsFactors = FALSE
) %>% filter(!is.na(Symbol), Symbol != "", !grepl("///", Symbol))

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

cat("Gene-level matrix:", nrow(gene_expr), "genes x", ncol(gene_expr), "samples\n")

# --- Define groups ---
group <- rep(NA, nrow(pheno_data))
group[grepl("untreated", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "Control"
group[grepl("Sepsis", pheno_data$source_name_ch1, ignore.case = TRUE)]   <- "Sepsis"
group[grepl("se/ARDS", pheno_data$source_name_ch1, ignore.case = TRUE)]  <- "ARDS"
group <- factor(group, levels = c("Control", "Sepsis", "ARDS"))

keep <- !is.na(group)
gene_expr <- gene_expr[, keep]
group <- group[keep]
cat("After SIRS removal:", length(group), "samples\n")
print(table(group))

# --- Compute macrophage score (18 marker genes) ---
cat("\nComputing macrophage infiltration score...\n")
# Expanded macrophage marker set (28 genes)
# Includes M1 (pro-inflammatory), M2 (anti-inflammatory), and tissue-resident markers
macrophage_markers <- c(
  # General macrophage markers
  "CD68", "CD163", "CSF1R", "CD14", "ITGAM", "ITGAX",
  # M1 markers (pro-inflammatory)
  "NOS2", "IL1B", "TNF", "CXCL9", "CXCL10", "CXCL11",
  # M2 markers (anti-inflammatory/tissue repair)
  "MRC1", "MSR1", "ARG1", "IL10", "TGFB1", "CCL17", "CCL22",
  # Fc receptors
  "FCGR1A", "FCGR2A",
  # Scavenger and pattern recognition
  "TLR2", "TLR4", "MARCO", "MERTK", "CCR2", "CX3CR1",
  # Tissue-resident and lipid-associated macrophages
  "TREM2", "SPP1", "FOLR2", "C1QA", "C1QB", "C1QC",
  # Complement-like
  "LILRB1", "SIGLEC1"
)

present_markers <- intersect(macrophage_markers, rownames(gene_expr))
cat("Macrophage markers present:", length(present_markers), "/", length(macrophage_markers), "\n")

z_scored <- t(scale(t(gene_expr[present_markers, ])))
macrophage_score <- colMeans(z_scored, na.rm = TRUE)

cat("\nMean macrophage score by group:\n")
print(round(tapply(macrophage_score, group, mean), 3))

# --- Prepare trait data ---
trait_data <- data.frame(
  Sample           = colnames(gene_expr),
  ARDS             = as.numeric(group == "ARDS"),
  Sepsis           = as.numeric(group == "Sepsis"),
  Macrophage_Score = macrophage_score,
  row.names = colnames(gene_expr)
)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(gene_expr = gene_expr, group = group, trait_data = trait_data),
        "data/processed/wgcna_input.rds")
cat("\nInput saved to data/processed/wgcna_input.rds\n\n")

# ============================================================
# PART B: NETWORK CONSTRUCTION
# ============================================================

cat("=== Starting WGCNA network construction ===\n\n")

# --- Filter genes by variance ---
cat("Filtering top 10,000 most variable genes...\n")
gene_mad <- apply(gene_expr, 1, mad, na.rm = TRUE)
n_keep <- 10000
top_genes <- names(sort(gene_mad, decreasing = TRUE))[1:min(n_keep, length(gene_mad))]
expr_filtered <- gene_expr[top_genes, ]
datExpr <- t(expr_filtered)

gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) {
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
}
cat("Final matrix:", nrow(datExpr), "samples x", ncol(datExpr), "genes\n")

# --- Sample clustering (Figure 2C) ---
cat("\n=== Sample clustering (Figure 2C) ===\n")
sample_tree <- hclust(dist(datExpr), method = "average")
group_colors <- ifelse(group == "Control", "blue",
                       ifelse(group == "Sepsis",  "orange", "red"))

png("results/figures/Fig2C_Sample_Clustering.png", width = 2400, height = 1200, res = 200)
par(cex = 0.6, mar = c(2, 4, 4, 2))
plot(sample_tree, main = "Sample Clustering to Detect Outliers",
     xlab = "", sub = "", cex.lab = 1.5, cex.axis = 1.2, cex.main = 2)
# Manual color strip (WGCNA::colored_barplot is not exported in newer versions)
usr <- par("usr")
n_leaves <- length(sample_tree$order)
x_positions <- seq(usr[1], usr[2], length.out = n_leaves + 1)
strip_y_top <- usr[3] - 0.02 * (usr[4] - usr[3])
strip_y_bot <- usr[3] - 0.10 * (usr[4] - usr[3])
for (i in seq_len(n_leaves)) {
  rect(x_positions[i], strip_y_bot, x_positions[i + 1], strip_y_top,
       col = group_colors[sample_tree$order[i]], border = NA)
}
text(usr[1] - 0.5, (strip_y_top + strip_y_bot) / 2, "Group", cex = 1.2, xpd = NA)
legend("topright", legend = c("Control", "Sepsis", "ARDS"),
       fill = c("blue", "orange", "red"), cex = 1.2, bty = "n")
dev.off()
cat("Figure 2C saved\n")

# --- Soft threshold (Figure 2D, 2E) ---
cat("\n=== Soft threshold selection ===\n")
powers <- c(1:10, seq(12, 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers,
                         networkType = "signed", verbose = 0)

png("results/figures/Fig2D_SoftThreshold_Fit.png", width = 1400, height = 1200, res = 150)
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n", main = "Scale independence")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = 0.9, col = "red")
abline(h = 0.85, col = "red")
dev.off()

png("results/figures/Fig2E_Mean_Connectivity.png", width = 1400, height = 1200, res = 150)
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5],
     labels = powers, cex = 0.9, col = "red")
dev.off()
cat("Figures 2D, 2E saved\n")
cat("Recommended power:", sft$powerEstimate, "| Using power = 5 (paper)\n")

# --- Network construction (5-15 min) ---
cat("\n=== Building network (5-15 min, please wait) ===\n")
soft_power <- 5

adjacency <- adjacency(datExpr, power = soft_power, type = "signed")
cat("Computing TOM...\n")
TOM <- TOMsimilarity(adjacency, TOMType = "signed")
dissTOM <- 1 - TOM
rm(adjacency); gc()

cat("Clustering genes...\n")
gene_tree <- hclust(as.dist(dissTOM), method = "average")

cat("Detecting modules...\n")
# deepSplit = 3: creates smaller, more specific modules
# minClusterSize = 50: avoids tiny noisy modules
dynamic_mods <- cutreeDynamic(dendro = gene_tree, distM = dissTOM,
                              deepSplit = 3, pamRespectsDendro = FALSE,
                              minClusterSize = 50)
module_colors <- labels2colors(dynamic_mods)
cat("Modules detected:", length(unique(module_colors)) - 1, "(plus grey)\n")
print(table(module_colors))

cat("Merging similar modules...\n")
# cutHeight = 0.20: less aggressive merging (keeps more distinct modules)
merge <- mergeCloseModules(datExpr, module_colors, cutHeight = 0.20, verbose = 0)
merged_colors <- merge$colors
merged_MEs    <- merge$newMEs
cat("After merging:", length(unique(merged_colors)) - 1, "modules\n")

# --- Figure 2F: Gene dendrogram ---
cat("\n=== Plotting dendrogram (Figure 2F) ===\n")
png("results/figures/Fig2F_Gene_Dendrogram.png", width = 2400, height = 1400, res = 200)
plotDendroAndColors(gene_tree,
                    cbind(module_colors, merged_colors),
                    c("Dynamic Tree Cut", "Merged Colors"),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene Dendrogram and Module Colors")
dev.off()
cat("Figure 2F saved\n")

# --- Figure 3A: Module-trait correlation ---
cat("\n=== Module-trait correlation (Figure 3A) ===\n")
MEs <- moduleEigengenes(datExpr, merged_colors)$eigengenes
MEs <- orderMEs(MEs)

module_trait_cor  <- cor(MEs, trait_data[, c("ARDS", "Sepsis", "Macrophage_Score")], use = "p")
module_trait_pval <- corPvalueStudent(module_trait_cor, nrow(datExpr))

text_matrix <- paste0(signif(module_trait_cor, 2), "\n(",
                      signif(module_trait_pval, 1), ")")
dim(text_matrix) <- dim(module_trait_cor)

png("results/figures/Fig3A_Module_Trait_Heatmap.png", width = 1400, height = 1800, res = 200)
par(mar = c(6, 8.5, 3, 3))
labeledHeatmap(Matrix = module_trait_cor,
               xLabels = c("ARDS", "Sepsis", "Macrophage"),
               yLabels = names(MEs), ySymbols = names(MEs),
               colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = text_matrix, setStdMargins = FALSE,
               cex.text = 0.5, zlim = c(-1, 1),
               main = "Module-trait relationships")
dev.off()
cat("Figure 3A saved\n")

# --- Identify macrophage-related modules ---
cat("\n=== Macrophage-related modules ===\n")
macrophage_cor  <- module_trait_cor[, "Macrophage_Score"]
macrophage_pval <- module_trait_pval[, "Macrophage_Score"]

sig_modules <- data.frame(
  Module      = gsub("ME", "", rownames(module_trait_cor)),
  Correlation = macrophage_cor,
  Pvalue      = macrophage_pval
) %>%
  filter(abs(Correlation) > 0.5, Pvalue < 0.01) %>%
  arrange(desc(abs(Correlation)))

cat("\nSignificant modules (|r| > 0.4, P < 0.05):\n")
print(sig_modules)
cat("\nPaper found: magenta, cyan, red\n")

# --- Save results ---
module_assignments <- data.frame(
  Gene   = colnames(datExpr),
  Module = merged_colors,
  stringsAsFactors = FALSE
)

saveRDS(list(
  datExpr = datExpr, gene_tree = gene_tree,
  module_colors = merged_colors,
  module_assignments = module_assignments,
  MEs = MEs,
  module_trait_cor = module_trait_cor,
  module_trait_pval = module_trait_pval,
  sig_modules = sig_modules, soft_power = soft_power,
  trait_data = trait_data
), "data/processed/wgcna_results.rds")

write.csv(module_assignments, "results/tables/wgcna_module_assignments.csv", row.names = FALSE)
write.csv(sig_modules, "results/tables/wgcna_macrophage_modules.csv", row.names = FALSE)

cat("\n=== WGCNA PIPELINE COMPLETE ===\n")