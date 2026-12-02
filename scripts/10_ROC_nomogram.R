# Script: 10_ROC_nomogram.R
# Purpose: ROC curves and nomogram for final diagnostic model
# Reproduces: Figures 6D-M, 7A-B
# Reference: Li et al. 2023

library(pROC)
library(rms)
library(dplyr)

cat("========================================\n")
cat("ROC and Nomogram Analysis\n")
cat("========================================\n\n")

# === PART 1: LOAD DATA ===
wgcna_input <- readRDS("data/processed/wgcna_input.rds")
gene_expr   <- wgcna_input$gene_expr
group       <- wgcna_input$group

ml_genes <- read.csv("results/tables/ML_final_genes.csv")$Gene
cat("ML genes:", paste(ml_genes, collapse = ", "), "\n\n")

keep <- group %in% c("Control", "ARDS")
X <- t(gene_expr[ml_genes, keep])
y_binary <- as.numeric(group[keep] == "ARDS")

# === PART 2: INDIVIDUAL ROC (Fig 6) ===
cat("=== Individual ROC curves ===\n")
roc_list <- list()
for (g in ml_genes) {
  roc_obj <- roc(y_binary, X[, g], quiet = TRUE)
  roc_list[[g]] <- roc_obj
  cat(sprintf("  %-10s AUC = %.3f\n", g, auc(roc_obj)))
}

png("results/figures/Fig6_ROC_Individual.png", width = 1600, height = 1400, res = 150)
plot(roc_list[[1]], col = 1, main = "ROC Curves of ML Genes")
if (length(roc_list) > 1) {
  for (i in 2:length(roc_list)) {
    plot(roc_list[[i]], col = i, add = TRUE)
  }
}
legend("bottomright", legend = names(roc_list),
       col = seq_along(roc_list), lwd = 2, cex = 0.8)
dev.off()

# === PART 3: LOGISTIC MODEL + NOMOGRAM ===
cat("\n=== Logistic model + Nomogram ===\n")

df_model <- data.frame(y = y_binary, X)
dd <- datadist(df_model); options(datadist = "dd")

f <- as.formula(paste("y ~", paste(ml_genes, collapse = " + ")))
fit_lrm <- lrm(f, data = df_model)

# Nomogram
png("results/figures/Fig7A_Nomogram.png", width = 2000, height = 1800, res = 200)
nom <- nomogram(fit_lrm,
                fun = plogis,
                fun.at = c(0.1, 0.3, 0.5, 0.7, 0.9),
                funlabel = "ARDS Probability")
plot(nom, xfrac = 0.35, main = "Diagnostic Nomogram")
dev.off()

# === PART 4: COMBINED MODEL ROC ===
pred <- predict(fit_lrm, type = "fitted")
roc_model <- roc(y_binary, pred, quiet = TRUE)
cat(sprintf("\nCombined model AUC = %.3f\n", auc(roc_model)))

png("results/figures/Fig7B_ROC_Model.png", width = 1400, height = 1200, res = 150)
plot(roc_model, col = "blue",
     main = sprintf("Model ROC (AUC = %.3f)", auc(roc_model)))
dev.off()

# Save model summary
sink("results/tables/logistic_model_summary.txt")
print(fit_lrm)
sink()

cat("\n=== ROC/NOMOGRAM COMPLETE ===\n")