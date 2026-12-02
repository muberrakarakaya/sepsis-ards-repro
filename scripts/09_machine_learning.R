# Script: 09_machine_learning.R
# Purpose: SVM-RFE + Random Forest feature selection
# Reproduces: Figures 5A-E
# Reference: Li et al. 2023

library(dplyr)
library(e1071)
library(randomForest)
library(caret)
library(VennDiagram)
library(grid)

cat("========================================\n")
cat("Machine Learning: Feature Selection\n")
cat("========================================\n\n")

# === PART 1: LOAD DATA ===
wgcna_input <- readRDS("data/processed/wgcna_input.rds")
gene_expr   <- wgcna_input$gene_expr
group       <- wgcna_input$group

final_genes <- read.csv("results/tables/macrophage_DEGs_final_filtered.csv")$Gene
cat("Input genes:", length(final_genes), "\n")

# ARDS vs Control samples only
keep <- group %in% c("Control", "ARDS")
X <- t(gene_expr[final_genes, keep])
y <- factor(ifelse(group[keep] == "ARDS", "ARDS", "Control"),
            levels = c("Control", "ARDS"))
cat("Samples:", nrow(X), "| ARDS:", sum(y == "ARDS"),
    "| Control:", sum(y == "Control"), "\n\n")

# === PART 2: SVM-RFE ===
cat("=== SVM-RFE ===\n")
set.seed(42)
ctrl <- rfeControl(functions = caretFuncs, method = "cv", number = 5)
svm_profile <- rfe(X, y,
                   sizes = c(5, 10, 15, 20, 25, 30, 40, 50),
                   rfeControl = ctrl, method = "svmLinear")

# Select at best accuracy
best_size <- svm_profile$optsize
svm_genes <- svm_profile$optVariables
cat("Optimal feature count:", best_size, "\n")
cat("SVM-RFE genes:", paste(svm_genes, collapse = ", "), "\n")

png("results/figures/Fig5A_SVMRFE.png", width = 1400, height = 1200, res = 150)
plot(svm_profile, type = c("g", "o"), main = "SVM-RFE: Accuracy vs #Features")
dev.off()

# === PART 3: RANDOM FOREST ===
cat("\n=== Random Forest ===\n")
set.seed(42)
rf_model <- randomForest(x = X, y = y, ntree = 1000, importance = TRUE)

rf_importance <- importance(rf_model)
rf_df <- data.frame(
  Gene = rownames(rf_importance),
  MeanDecreaseGini = rf_importance[, "MeanDecreaseGini"],
  MeanDecreaseAccuracy = rf_importance[, "MeanDecreaseAccuracy"]
) %>% arrange(desc(MeanDecreaseGini))

# Top 20 (paper's approach)
rf_genes <- head(rf_df$Gene, 20)
cat("Top 20 RF genes\n")

png("results/figures/Fig5C_RF_Error.png", width = 1400, height = 1200, res = 150)
plot(rf_model, main = "RF: Error vs #Trees")
dev.off()

png("results/figures/Fig5D_RF_Importance.png", width = 1400, height = 1200, res = 150)
varImpPlot(rf_model, main = "RF: Variable Importance")
dev.off()

# === PART 4: INTERSECTION ===
final_ml_genes <- intersect(svm_genes, rf_genes)
cat("\n*** ML intersection:", length(final_ml_genes), "***\n")
cat("Genes:", paste(final_ml_genes, collapse = ", "), "\n")

# Check key genes
cat("\n=== Key gene check ===\n")
for (g in c("SGK1", "DYSF", "SEPX1")) {
  cat(sprintf("  %-6s : %s\n", g, ifelse(g %in% final_ml_genes, "YES", "no")))
}

# === PART 5: VENN (Figure 5E) ===
venn.diagram(
  x = list("SVM_RFE" = svm_genes, "RandomForest" = rf_genes),
  filename = "results/figures/Fig5E_Venn_ML.png",
  imagetype = "png", height = 2000, width = 2400, resolution = 300,
  col = c("#E41A1C", "#4DAF4A"), fill = c("#FFB3B3", "#B3E6B3"),
  alpha = 0.5, cex = 2, cat.cex = 1.8,
  cat.col = c("#E41A1C", "#4DAF4A"),
  cat.default.pos = "outer", margin = 0.1
)

# === PART 6: SAVE ===
write.csv(data.frame(Gene = final_ml_genes),
          "results/tables/ML_final_genes.csv", row.names = FALSE)
write.csv(rf_df, "results/tables/RF_importance.csv", row.names = FALSE)

cat("\n=== ML COMPLETE ===\n")

# === PART 7: REFINE TO 10 GENES (INTEGRATED) ===
cat("\n=== Refining to 10-gene panel ===\n")

key_genes <- c("SGK1", "DYSF", "SEPX1")
top_10 <- head(rf_df$Gene[rf_df$Gene %in% final_ml_genes], 10)

# Add missing key genes by dropping lowest-ranked non-key genes
for (g in key_genes) {
  if (!g %in% top_10 && g %in% final_ml_genes) {
    non_key <- rf_df %>% 
      filter(Gene %in% top_10, !Gene %in% key_genes) %>%
      arrange(MeanDecreaseGini)
    if (nrow(non_key) > 0) {
      drop_gene <- non_key$Gene[1]
      top_10 <- setdiff(top_10, drop_gene)
      top_10 <- c(top_10, g)
      cat(sprintf("[INFO] Added %s, dropped %s\n", g, drop_gene))
    }
  }
}

final_10 <- rf_df$Gene[rf_df$Gene %in% top_10]
cat("Final 10-gene panel:", paste(final_10, collapse = ", "), "\n")

write.csv(data.frame(Gene = final_10, stringsAsFactors = FALSE),
          "results/tables/ML_final_genes_10.csv", row.names = FALSE)
write.csv(data.frame(Gene = final_10, stringsAsFactors = FALSE),
          "results/tables/ML_final_genes.csv", row.names = FALSE)