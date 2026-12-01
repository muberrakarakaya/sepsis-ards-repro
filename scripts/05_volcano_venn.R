# Script: 05_volcano_venn.R
# Purpose: Reproduce Figure 1A, 1B (Volcano plots) and Figure 1C (Venn diagram)
# Based on: Li et al., Scientific Reports 2023

# Install required packages if needed
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
if (!requireNamespace("VennDiagram", quietly = TRUE)) install.packages("VennDiagram")
if (!requireNamespace("grid", quietly = TRUE)) install.packages("grid")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")

library(ggplot2)
library(ggrepel)
library(VennDiagram)
library(grid)
library(limma)
library(dplyr)

# 1. Reload the gene-level data and re-run DEG analysis
cat("Loading gene-level data and preparing DEG lists...\n")
gse <- readRDS("data/raw/GSE32707_raw.rds")
expr_data <- log2(exprs(gse[[1]]) + 1)
pheno_data <- pData(gse[[1]])

# Load platform annotation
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

# Define groups
group <- rep(NA, nrow(pheno_data))
group[grepl("untreated", pheno_data$source_name_ch1, ignore.case = TRUE)] <- "Control"
group[grepl("Sepsis", pheno_data$source_name_ch1, ignore.case = TRUE)]   <- "Sepsis"
group[grepl("se/ARDS", pheno_data$source_name_ch1, ignore.case = TRUE)]  <- "ARDS"
group <- factor(group, levels = c("Control", "Sepsis", "ARDS"))

keep <- !is.na(group)
gene_expr <- gene_expr[, keep]
group <- group[keep]

# Fit model
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit <- lmFit(gene_expr, design)
contrast_matrix <- makeContrasts(
  Sepsis_vs_Control = Sepsis - Control,
  ARDS_vs_Control   = ARDS - Control,
  levels = design
)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix))

# Get full results (without threshold) for volcano plots
res_sepsis <- topTable(fit2, coef = "Sepsis_vs_Control", number = Inf, sort.by = "none")
res_ards   <- topTable(fit2, coef = "ARDS_vs_Control",   number = Inf, sort.by = "none")

# 2. FUNCTION: Create volcano plot data
make_volcano_data <- function(res, lfc_thr = 1, pval_thr = 0.05) {
  df <- data.frame(
    Gene   = rownames(res),
    logFC  = res$logFC,
    PValue = res$P.Value,
    adjP   = res$adj.P.Val
  )
  df$Change <- "NOT"
  df$Change[df$adjP < pval_thr & df$logFC >  lfc_thr] <- "UP"
  df$Change[df$adjP < pval_thr & df$logFC < -lfc_thr] <- "DOWN"
  return(df)
}

volcano_sepsis <- make_volcano_data(res_sepsis)
volcano_ards   <- make_volcano_data(res_ards)

cat("\n=== DEG counts for Volcano plot ===\n")
cat("Sepsis: UP =", sum(volcano_sepsis$Change == "UP"), 
    "| DOWN =", sum(volcano_sepsis$Change == "DOWN"), "\n")
cat("ARDS:   UP =", sum(volcano_ards$Change == "UP"),
    "| DOWN =", sum(volcano_ards$Change == "DOWN"), "\n")

# 3. FUNCTION: Draw volcano plot (mimicking Figure 1A/B)
plot_volcano <- function(df, title, up_color = "#E41A1C", down_color = "#377EB8") {
  # Label top 10 most significant DEGs
  top_genes <- df %>% 
    filter(Change != "NOT") %>% 
    arrange(adjP) %>% 
    head(10)
  
  p <- ggplot(df, aes(x = logFC, y = -log10(PValue), color = Change)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = c("UP" = up_color, "DOWN" = down_color, "NOT" = "grey70")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", alpha = 0.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", alpha = 0.5) +
    geom_text_repel(data = top_genes, aes(label = Gene), 
                    size = 3, max.overlaps = 20, show.legend = FALSE) +
    labs(title = title,
         x = expression(log[2]~"Fold Change"),
         y = expression(-log[10]~"(P-value)")) +
    theme_bw() +
    theme(
      plot.title   = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "right",
      legend.title = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

# 4. Generate and save Volcano plots
cat("\nGenerating volcano plots...\n")
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

p1 <- plot_volcano(volcano_sepsis, "Sepsis vs Control")
p2 <- plot_volcano(volcano_ards,   "Sepsis-induced ARDS vs Control")

ggsave("results/figures/Fig1A_Volcano_Sepsis_vs_Control.png", p1, 
       width = 7, height = 6, dpi = 300)
ggsave("results/figures/Fig1B_Volcano_ARDS_vs_Control.png",  p2, 
       width = 7, height = 6, dpi = 300)
cat("Volcano plots saved to results/figures/\n")

# 5. Get DEG lists for Venn diagram
deg_sepsis <- volcano_sepsis %>% filter(Change != "NOT") %>% pull(Gene)
deg_ards   <- volcano_ards   %>% filter(Change != "NOT") %>% pull(Gene)

cat("\n=== DEG list sizes ===\n")
cat("Sepsis DEGs:", length(deg_sepsis), "\n")
cat("ARDS DEGs:  ", length(deg_ards), "\n")
cat("Common DEGs:", length(intersect(deg_sepsis, deg_ards)), "\n")
cat("(Paper reports 325 common DEGs)\n")

# 6. Create Venn Diagram (Figure 1C)
cat("\nGenerating Venn diagram...\n")
venn.diagram(
  x = list("Sepsis vs Control" = deg_sepsis,
           "Sepsis-induced ARDS vs Control" = deg_ards),
  filename = "results/figures/Fig1C_Venn_DEGs.png",
  imagetype = "png",
  height = 2000,
  width  = 2400,
  resolution = 300,
  col = c("#E41A1C", "#4DAF4A"),
  fill = c("#FFB3B3", "#B3E6B3"),
  alpha = 0.5,
  cex = 2,
  cat.cex = 1.8,
  cat.col = c("#E41A1C", "#4DAF4A"),
  cat.default.pos = "outer",
  margin = 0.1
)
cat("Venn diagram saved to results/figures/\n")

# 7. Save DEG lists for downstream analyses
write.csv(data.frame(Gene = deg_sepsis), "results/tables/DEG_list_sepsis.csv", row.names = FALSE)
write.csv(data.frame(Gene = deg_ards),   "results/tables/DEG_list_ards.csv",   row.names = FALSE)
write.csv(data.frame(Gene = intersect(deg_sepsis, deg_ards)), 
          "results/tables/DEG_list_common.csv", row.names = FALSE)

cat("\n=== All Figures 1A, 1B, 1C generated! ===\n")
cat("Check: results/figures/\n")
cat("  - Fig1A_Volcano_Sepsis_vs_Control.png\n")
cat("  - Fig1B_Volcano_ARDS_vs_Control.png\n")
cat("  - Fig1C_Venn_DEGs.png\n")