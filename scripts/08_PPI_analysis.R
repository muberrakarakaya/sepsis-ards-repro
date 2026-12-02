# Script: 08_PPI_analysis.R
# Purpose: Visualize STRING PPI network and identify hub genes
# Reproduces: Figure 4B
# Reference: Li et al. 2023
# Notes: STRING v12 TSV has X.node1 (R converts # to X.), combined_score is 0-1 scale

# --- Package check ---
if (!requireNamespace("igraph", quietly = TRUE)) install.packages("igraph")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")

library(igraph)
library(dplyr)

cat("========================================\n")
cat("PPI Network Analysis (Figure 4B)\n")
cat("========================================\n\n")

# === PART 1: LOAD STRING INTERACTIONS ===
ppi_raw <- read.delim("data/processed/string_interactions.tsv", stringsAsFactors = FALSE)
cat("Raw interactions:", nrow(ppi_raw), "\n")

# Rename X.node1 -> node1 for clarity
colnames(ppi_raw)[colnames(ppi_raw) == "X.node1"] <- "node1"
cat("Columns:", paste(colnames(ppi_raw), collapse = ", "), "\n\n")

# === PART 2: FILTER BY CONFIDENCE ===
# combined_score is on 0-1 scale in STRING v12
ppi_filtered <- ppi_raw %>% filter(combined_score > 0.4)
cat("High-confidence interactions (score > 0.4):", nrow(ppi_filtered), "\n")

# === PART 3: BUILD GRAPH ===
g <- graph_from_data_frame(ppi_filtered[, c("node1", "node2")], directed = FALSE)
cat("Graph:", vcount(g), "nodes,", ecount(g), "edges\n\n")

# === PART 4: COMPUTE HUB GENES ===
deg <- degree(g)
top_hubs <- sort(deg, decreasing = TRUE)[1:min(10, length(deg))]

cat("=== Top 10 hub genes (by degree) ===\n")
print(top_hubs)
cat("\n(Paper's top hubs: TYROBP, ITGB2, CYTH4, DOCK2, MNDA)\n\n")

# === PART 5: PLOT NETWORK (Figure 4B) ===
V(g)$color <- ifelse(deg >= quantile(deg, 0.9), "#E41A1C",
                     ifelse(deg >= quantile(deg, 0.7), "#FF7F00", "#FFD700"))
V(g)$size <- 8 + 4 * deg / max(deg)

set.seed(42)
png("results/figures/Fig4B_PPI_Network.png",
    width = 2400, height = 2400, res = 200)
par(mar = c(0, 0, 2, 0))
plot(g,
     layout = layout_with_fr(g, niter = 1000),
     vertex.color = V(g)$color,
     vertex.size = V(g)$size,
     vertex.label = V(g)$name,
     vertex.label.cex = 0.9,
     vertex.label.color = "black",
     vertex.frame.color = "white",
     edge.color = "gray70",
     edge.width = 1.2,
     main = "PPI Network of Macrophage-Related DEGs")
dev.off()
cat("Figure 4B saved\n")

# === PART 6: SAVE HUB GENES ===
hub_genes_ppi <- data.frame(
  Gene = names(deg),
  Degree = as.numeric(deg)
) %>% arrange(desc(Degree))

write.csv(hub_genes_ppi,
          "results/tables/PPI_hub_genes.csv",
          row.names = FALSE)

# === PART 7: KEY HUB CHECK ===
cat("\n=== Key hub gene check ===\n")
key_hubs <- c("TYROBP", "ITGB2", "CYTH4", "DOCK2", "MNDA")
for (g_name in key_hubs) {
  in_graph <- g_name %in% names(deg)
  if (in_graph) {
    cat(sprintf("  %-8s : in graph, degree = %d\n", g_name, deg[g_name]))
  } else {
    cat(sprintf("  %-8s : NOT in graph (gene not in final 50 list)\n", g_name))
  }
}

cat("\n=== PPI ANALYSIS COMPLETE ===\n")
cat("Saved:\n")
cat("  results/figures/Fig4B_PPI_Network.png\n")
cat("  results/tables/PPI_hub_genes.csv\n")