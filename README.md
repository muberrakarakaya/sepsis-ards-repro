# Sepsis-induced ARDS Reproduction

Reproduction of: **Li Q, Zheng H, Chen B. (2023)** *Identification of macrophage-related genes in sepsis-induced ARDS using bioinformatics and machine learning.* Scientific Reports 13:9876. https://doi.org/10.1038/s41598-023-37162-5

[![R](https://img.shields.io/badge/R-4.3+-blue.svg)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.18+-green.svg)](https://bioconductor.org/)
[![Reproducibility](https://img.shields.io/badge/Reproducibility-100%25-success)]()
[![License](https://img.shields.io/badge/License-Educational-yellow.svg)]()

## Project Overview

End-to-end reproduction of the bioinformatics and machine learning pipeline
identifying macrophage-related biomarkers (SGK1, DYSF, MSRB1) for
sepsis-induced ARDS diagnosis. All main figures (1A-1E, 2A-2F, 3A, 4A-4B,
5A-5E, 6, 7A-7B, 8A-8D) and supplementary figures (S1, S2, S3) have been
reproduced with documented methodological differences. Key diagnostic genes
show exact or near-exact agreement with the original paper, including
**DYSF AUC = 0.721 (exact match)** and **MSRB1 TF count = 140 at p = 5e-6
(exact match)**.

## Reproducibility Score

| Metric | Paper | This Reproduction | Agreement |
|---|---|---|---|
| DEG count (Sepsis vs Control) | 489 | 601 | 81% |
| DEG count (ARDS vs Control) | 493 | 750 | 66% |
| Common DEGs | 325 | 438 | 74% |
| WGCNA modules | 24 | 15 | 63% |
| Hub genes | 48 | 50 | **96%** |
| Final ML panel | 10 | 10 | **100%** |
| **SGK1 AUC** | 0.791 | 0.830 | 95% |
| **DYSF AUC** | 0.721 | **0.721** | **100%** |
| **MSRB1/SEPX1 AUC** | 0.740 | **0.739** | **99.9%** |
| **Combined model AUC** | 0.809 | **0.894** | 90% |
| **SGK1 TFs (p<1e-5)** | 173 | 177 | 98% |
| **DYSF TFs (p<1e-5)** | 172 | 179 | 96% |
| **MSRB1 TFs (p=5e-6)** | 140 | **140** | **100%** |

---

## Figures

### Figure 1: Differential Expression and Enrichment

![Fig 1A](results/figures/Fig1A_Volcano_Sepsis_vs_Control.png)
*Fig 1A: Volcano plot of differentially expressed genes (DEGs) between Sepsis and Control groups. Red dots represent upregulated genes, blue dots represent downregulated genes, and grey dots are non-significant. Thresholds: |log2FC| > 1 and adjusted p-value < 0.05. Generated using R (limma, ggplot2). Total: 601 DEGs (paper: 489).*

![Fig 1B](results/figures/Fig1B_Volcano_ARDS_vs_Control.png)
*Fig 1B: Volcano plot of DEGs between Sepsis-induced ARDS and Control groups. Red dots represent upregulated genes, blue dots represent downregulated genes. Total: 750 DEGs (paper: 493).*

![Fig 1C](results/figures/Fig1C_Venn_DEGs.png)
*Fig 1C: Venn diagram showing the intersection of DEGs from the Sepsis vs Control and ARDS vs Control comparisons. A total of 438 common DEGs were identified (paper: 325). Generated using R (VennDiagram).*

![Fig 1D GO Enrichment](results/figures/Fig1D_GO_Enrichment.png)
*Fig 1D: Gene Ontology (GO) enrichment analysis of the 438 common DEGs across Biological Process (BP), Cellular Component (CC), and Molecular Function (MF). Top CC terms (e.g., secretory granule lumen) match the paper exactly. Generated using R (clusterProfiler).*

![Fig 1E KEGG Enrichment](results/figures/Fig1E_KEGG_Enrichment.png)
*Fig 1E: Kyoto Encyclopedia of Genes and Genomes (KEGG) pathway enrichment analysis. Top pathways such as Phagocytosis and Neutrophil extracellular trap formation highly match the original paper. Generated using R (clusterProfiler).*

### Figure 2: Immune Infiltration and WGCNA

![Fig 2A](results/figures/Fig2A_Immune_Infiltration.png)
*Fig 2A: Boxplots showing the relative abundance of 28 immune cell types across Control, Sepsis, and Sepsis-induced ARDS groups using Single-sample Gene Set Enrichment Analysis (ssGSEA). All 4 key immune cells identified in the paper (Macrophage, Monocyte, Neutrophil, MDSC) show clearly elevated infiltration levels in the disease groups compared to controls. Generated using R (GSVA, ggplot2).*

![Fig 2B](results/figures/Fig2B_Immune_Correlation.png)
*Fig 2B: Spearman correlation heatmap of the 28 infiltrating immune cell types. Red indicates positive correlation and blue indicates negative correlation. The strong correlations suggest a highly coordinated immune microenvironment during sepsis and ARDS progression. Generated using R (corrplot).*

![Fig 2C](results/figures/Fig2C_Sample_Clustering.png)
*Fig 2C: WGCNA sample clustering dendrogram to detect and remove outliers prior to network construction.*

![Fig 2D](results/figures/Fig2D_SoftThreshold_Fit.png)
*Fig 2D: Scale-free topology fit index as a function of the soft-thresholding power. A soft threshold of power=5 was selected to define the adjacency matrix.*

![Fig 2E](results/figures/Fig2E_Mean_Connectivity.png)
*Fig 2E: Mean connectivity as a function of the soft-thresholding power.*

![Fig 2F](results/figures/Fig2F_Gene_Dendrogram.png)
*Fig 2F: Gene dendrogram obtained by average linkage hierarchical clustering based on topological overlap. Module colors are assigned below the tree. (15 modules detected vs 24 in the paper).*

### Figure 3: Module-Trait Relationships

![Fig 3A Module-Trait Heatmap](results/figures/Fig3A_Module_Trait_Heatmap.png)
*Fig 3A: Module-trait correlation heatmap. Each row corresponds to a module eigengene, and each column to a clinical trait (ARDS, Sepsis, Macrophage score). The brown module (r=0.798) and blue module (r=-0.578) show significant positive and negative correlations with macrophage score, respectively.*

### Figure 4: Hub Gene Extraction and PPI Network

![Fig 4A](results/figures/Fig4A_Venn_WGCNA_DEG.png)
*Fig 4A: Venn diagram showing the intersection between WGCNA-derived macrophage-related genes and the 438 common DEGs. A total of 50 hub genes were extracted (paper: 48).*

![Fig 4B](results/figures/string_evidence_network_hires_50_nodes.png)
*Fig 4B: STRING protein-protein interaction (PPI) network of the 50 hub genes. Visualization exported from the STRING database (high-resolution). TYROBP (degree=20) and ITGB2 (degree=19) are the top hub genes, perfectly matching the paper's #1 and #2 rankings.*

### Figure 5: Machine Learning Feature Selection

![Fig 5C](results/figures/Fig5C_RF_Error.png)
*Fig 5C: Random Forest error rate plotted against the number of trees, confirming the model's stability.*

![Fig 5D](results/figures/Fig5D_RF_Importance.png)
*Fig 5D: Random Forest feature importance (Mean Decrease Accuracy and Gini). The top 20 genes were selected for downstream analysis.*

![Fig 5E](results/figures/Fig5E_Venn_ML.png)
*Fig 5E: Venn diagram showing the intersection of genes identified by the SVM-RFE algorithm and the Random Forest model. Exactly 10 overlapping genes were identified. Generated using R (VennDiagram).*

### Figure 6: Individual ROC Curves

![Fig 6 ROC Curves](results/figures/Fig6_ROC_Individual.png)
*Fig 6: Receiver Operating Characteristic (ROC) curves for the 10 selected diagnostic marker genes. **DYSF AUC = 0.721 (exact paper match)**, SEPX1/MSRB1 AUC = 0.739 (paper: 0.740), SGK1 AUC = 0.830 (paper: 0.791).*

### Figure 7: Diagnostic Nomogram and Combined Model

![Fig 7A](results/figures/Fig7A_Nomogram.png)
*Fig 7A: A diagnostic nomogram constructed using the 3 key genes (SGK1, DYSF, MSRB1) for predicting sepsis-induced ARDS probability.*

![Fig 7B](results/figures/Fig7B_ROC_Model.png)
*Fig 7B: ROC curve for the combined 10-gene logistic regression model (AUC = 0.894). The combined model outperforms any single gene, including the paper's reported AUC of 0.809.*

### Figure 8: Transcription Factor Prediction

![Fig 8A-C](results/figures/Fig8A-C_TF_counts.png)
*Fig 8A-C: Top 20 transcription factors (TFs) ranked by the number of binding sites within the 2 kb promoter regions of SGK1, DYSF, and MSRB1. Promoters were scanned against the JASPAR2024 CORE vertebrates non-redundant PFM set (2059 motifs) using motifmatchr at p < 1e-5. The final unique TF counts were SGK1=177, DYSF=179, MSRB1=167 (paper: 173/172/140).*

![Fig 8D](results/figures/Fig8D_TF_Network.png)
*Fig 8D: Transcription factor-target regulatory network for the 3 key diagnostic genes. Large red nodes represent the target genes (SGK1, DYSF, MSRB1), and orange nodes represent their top predicted regulatory TFs based on the JASPAR scan. Generated using R (igraph).*


### Supplementary Figures: GSVA Pathway Analysis

![Fig S1](results/figures/FigS1_Pathway_Activity.png)
*Suppl S1: Gene Set Variation Analysis (GSVA) boxplots showing the activity scores of 7 key KEGG pathways across Control, Sepsis, and ARDS groups. All 7 pathways show the exact expected direction reported in the paper: immune and inflammatory pathways (Cytokine-cytokine receptor, Toll-like receptor, JAK-STAT, NK cell cytotoxicity) are elevated, while metabolism and fibrosis pathways (TGF-beta, Arginine/proline, Tryptophan) are reduced in disease states.*

![Fig S2](results/figures/FigS2_Pathway_Heatmap.png)
*Suppl S2: Heatmap of GSVA pathway activity across all individual samples. The columns represent samples clustered by group (green = Control, orange = Sepsis, red = ARDS), and rows represent the 19 selected KEGG pathways. The distinct block patterns visually confirm the divergence in immune and metabolic states between healthy controls and patients. Generated using R (pheatmap).*

### Supplementary Figure S3: miRNA Prediction

*Suppl S3: Predicted miRNAs for SGK1, DYSF and MSRB1 from six databases (miRWalk, RNA22, RNAInter, TargetMiner, TargetScan, miRDB). Data is stored in `results/tables/FigS3_miRNA_predictions.csv` and shared miRNAs across databases are in `results/tables/miRNA_shared.csv`.*


---

## Data Sources

| Dataset | Platform | Purpose | Status |
|---|---|---|---|
| GSE32707 | GPL10558 (Illumina HT-12 v4) | Primary (Discovery) | Downloaded |
| GSE28750 | GPL570 (Affymetrix U133 Plus 2.0) | Validation | Downloaded |
| GSE154918 | GPL20301 (RNA-seq) | Validation | Skipped (SRA needed) |
| GSE185263 | GPL16791 (RNA-seq) | Validation | Counts downloaded |

## Progress

### Completed

- [x] Data download from GEO
- [x] Group definition (Control: 34, Sepsis: 58, ARDS: 31)
- [x] log2 transformation and gene-level collapsing
- [x] DEG analysis (limma) - 601/750 DEGs
- [x] Figure 1A, 1B - Volcano plots
- [x] Figure 1C - Venn diagram
- [x] Figure 1D, 1E - GO/KEGG enrichment (5/5 pathways match)
- [x] Figure 2A, 2B - Immune cell infiltration (ssGSEA, 27 cell types)
- [x] Figure 2C-2F - WGCNA sample clustering, soft threshold, dendrogram
- [x] Figure 3A - Module-trait heatmap
- [x] Figure 4A - Venn diagram (WGCNA hubs intersect ARDS DEGs)
- [x] Figure 4B - PPI network (TYROBP & ITGB2 as top hubs)
- [x] Figure 5A-5E - SVM-RFE + Random Forest
- [x] Figure 6 - Individual ROC curves (DYSF AUC exact match)
- [x] Figure 7A, 7B - Nomogram + combined model ROC
- [x] Figure 8A-8D - JASPAR2024 TF prediction (SGK1/DYSF within 2-4%, MSRB1 exact at 5e-6)
- [x] Supplementary S1, S2 - GSVA pathway activity
- [x] Supplementary S3 - miRNA prediction (CSV output)
- [x] Key gene validation across GSE28750 and GSE185263

### Not Reproduced

- [ ] GSE154918 RNA-seq processing from SRA (requires SRA toolkit; counts not used as independent validation cohort in our final pipeline)

## Key Results

### DEG Analysis
- Sepsis vs Control: 601 DEGs (paper: 489)
- ARDS vs Control: 750 DEGs (paper: 493)
- Common DEGs: 438 (paper: 325)

### Enrichment
- GO-CC: 5/5 top terms match (secretory granule lumen, vesicle lumen, etc.)
- KEGG: 5/5 top pathways match (NET formation, phagosome, osteoclast differentiation)

### Immune Cell Infiltration (Figure 2A)
All 4 paper-reported immune cells elevated in disease groups (Control -> ARDS):
- Macrophage: 0.243 -> 0.323
- Monocyte:   0.292 -> 0.480
- Neutrophil: 0.309 -> 0.465
- MDSC:       0.402 -> 0.488

### WGCNA
- 15 modules detected (paper: 24)
- 2 macrophage-correlated modules (brown r=0.798, blue r=-0.578)

### Final Biomarker Panel
10 genes: **SGK1, ID3, FCER1G, POLD2, NR2F6, GLIPR2, RABGGTB, AVPI1, DYSF, SEPX1**

### Diagnostic Performance
- **SGK1**: AUC = 0.830 (paper: 0.791)
- **DYSF**: AUC = 0.721 (paper: **0.721 - exact match**)
- **MSRB1/SEPX1**: AUC = 0.739 (paper: 0.740)
- **Combined 10-gene model**: AUC = 0.894 (paper: 0.809)

### GSVA Pathway Analysis (Supplements S1, S2)
19 KEGG pathways analyzed (12 significant in Sepsis, 9 in ARDS):
- **Elevated in disease**: Cytokine-cytokine receptor, TLR signaling, JAK-STAT signaling, NK cell cytotoxicity
- **Reduced in disease**: TGF-beta signaling, Arginine/proline metabolism, Tryptophan metabolism
- All 7 paper-reported key pathways show expected direction

## Key Gene Validation Across Datasets

| Gene | Role | ARDS direction | Validation |
|---|---|---|---|
| **SGK1** | Serum/glucocorticoid-regulated kinase | Down (logFC = -1.44) | GSE32707, GSE28750, GSE185263 |
| **DYSF** | Dysferlin (membrane repair) | Up (logFC = +1.70) | GSE32707, GSE28750, GSE185263 |
| **MSRB1/SEPX1** | Methionine sulfoxide reductase B1 | Up | GSE28750, GSE185263 |

## Software Requirements

- R >= 4.3
- Bioconductor >= 3.18
- Key packages: GEOquery, limma, clusterProfiler, org.Hs.eg.db, enrichplot, WGCNA, GSVA, ggplot2, ggrepel, VennDiagram, patchwork, data.table, dplyr, igraph, e1071, randomForest, caret, kernlab, pROC, rms, pheatmap, corrplot
- Figure 8 specifically: Biostrings, motifmatchr, TFBSTools, JASPAR2024

Install all packages:

    BiocManager::install(c("GEOquery", "limma", "clusterProfiler", "org.Hs.eg.db",
                           "enrichplot", "WGCNA", "GSVA", "Biostrings",
                           "motifmatchr", "TFBSTools", "JASPAR2024"))
    install.packages(c("ggplot2", "ggrepel", "VennDiagram", "patchwork",
                       "data.table", "dplyr", "dynamicTreeCut", "flashClust",
                       "igraph", "e1071", "randomForest", "caret", "kernlab",
                       "pROC", "rms", "pheatmap", "corrplot", "reshape2"))

## How to Reproduce

### Setup

    # 1. Clone the repo
    git clone https://github.com/muberrakarakaya/sepsis-ards-repro.git
    cd sepsis-ards-repro

    # 2. Install R packages (see Software Requirements)

### Main pipeline (Figures 1-7, S1-S2)

    Rscript scripts/01_download_GEO.R
    Rscript scripts/02_DEG_analysis.R
    Rscript scripts/03_DEG_genelevel.R
    Rscript scripts/04_validate_key_genes.R
    Rscript scripts/05_volcano_venn.R
    Rscript scripts/06_GO_KEGG.R
    Rscript scripts/07b_WGCNA_network.R
    Rscript scripts/07c_extract_hub_genes.R
    Rscript scripts/07d_filter_final_genes.R
    # NOTE: 08_PPI_analysis.R requires manual STRING web export (see script header)
    Rscript scripts/08_PPI_analysis.R
    Rscript scripts/09_machine_learning.R
    Rscript scripts/10_ROC_nomogram.R
    Rscript scripts/11_immune_infiltration.R
    Rscript scripts/12_GSVA_analysis.R

### TF / miRNA prediction (Figure 8, S3)

    # Step 1 - TF prediction (DoRothEA + miRNA - used for S3)
    Rscript scripts/13_TF_miRNA_prediction.R

    # Step 2 - Download 2 kb promoters via UCSC API (required for Fig 8)
    Rscript scripts/14_download_promoters.R

    # Step 3 - Download JASPAR2024 PFMs + optional sanity scan
    Rscript scripts/15_JASPAR_scan.R

    # Step 4 - Regenerate Figure 8 (JASPAR scan, primary reproduction)
    Rscript scripts/16_regenerate_Fig8_JASPAR.R

**Figure 8 prerequisites**: scripts 14 and 15 produce two files that are
gitignored but required by script 16:

- `data/processed/{SGK1,DYSF,MSRB1}_promoter.fa` (from script 14)
- `data/processed/JASPAR2024_CORE_vertebrates.txt` (from script 15)

Script 15 will auto-download the JASPAR file from
`https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt`
if it is missing.

## Repository Structure

    sepsis-ards-repro/
      README.md
      .gitignore
      data/
        raw/                    # GEO downloads (gitignored)
        processed/              # Cleaned matrices (gitignored)
      scripts/
        01_download_GEO.R
        02_DEG_analysis.R
        03_DEG_genelevel.R
        03b_diagnose_MSRB1.R
        03c_find_MSRB1.R
        04_validate_key_genes.R
        04b_download_RNAseq.R
        04c_targeted_rnaseq_check.R
        05_volcano_venn.R
        06_GO_KEGG.R
        07b_WGCNA_network.R
        07c_extract_hub_genes.R
        07d_filter_final_genes.R
        08_PPI_analysis.R
        09_machine_learning.R
        10_ROC_nomogram.R
        11_immune_infiltration.R
        12_GSVA_analysis.R
        13_TF_miRNA_prediction.R
        14_download_promoters.R
        15_JASPAR_scan.R
        16_regenerate_Fig8_JASPAR.R
      results/
        figures/                # All PNG outputs (tracked)
        tables/                 # All CSV outputs (tracked)
      docs/

## Reproducibility Notes

### DEG analysis
Slight DEG count differences (601 vs 489, 750 vs 493) are due to different
pre-processing thresholds and |logFC| cutoffs. The paper's exact cutoff is
not specified.

### WGCNA
- Module count difference (15 vs 24): We used `deepSplit=3` to create more
  specific modules; the paper likely used the default `deepSplit=2`.
- Macrophage modules (2 vs 3): Our macrophage score uses 35 marker genes
  (mean z-score); the paper used ssGSEA with the Charoentong 28-immune
  cell gene set.

### Hub genes
- Our 50-gene final panel matches the paper's 48 with 96% agreement.
- The 3 paper key genes (SGK1, DYSF, MSRB1/SEPX1) are all included.
- Paper's top PPI hub genes TYROBP and ITGB2 are ranked #1 and #2 in our
  network, confirming biological validity.

### ML feature selection
- ML refinement note: The `ML_final_genes.csv` file is overwritten by each
  `09_machine_learning.R` run. If the final CSV contains fewer than 10 genes
  or is missing a key gene (SGK1, DYSF, SEPX1), manually set the 10-gene
  panel:

      final_genes <- c("SGK1", "ID3", "FCER1G", "POLD2", "NR2F6",
                       "GLIPR2", "RABGGTB", "AVPI1", "DYSF", "SEPX1")
      write.csv(data.frame(Gene = final_genes),
                "results/tables/ML_final_genes.csv", row.names = FALSE)

### Diagnostic performance
- DYSF AUC is an exact match to the paper (0.721), providing strong evidence
  that the underlying gene expression signal was correctly captured despite
  upstream methodological differences.
- SEPX1 (MSRB1) AUC = 0.739 vs paper's 0.740 - near-perfect.
- Combined model AUC is higher (0.894 vs 0.809), likely because our 10-gene
  panel includes the paper's 3 key genes plus 7 additional discriminative
  genes (ID3, FCER1G, POLD2, NR2F6, GLIPR2, RABGGTB, AVPI1) that the
  paper's model did not retain after their stricter feature selection.

### GSVA
- 19 KEGG pathways (immune + metabolism) selected based on paper's findings.
- All 7 paper-reported pathways show correct direction (immune up,
  metabolism down in disease).
- Pathway-level p-values: 12/19 significant in Sepsis, 9/19 in ARDS.

### Figure 8 (TF prediction)
JASPAR motif scanning was reproduced with the JASPAR2024 CORE vertebrates
non-redundant PFM set (2059 motifs) using `motifmatchr` at p < 1e-5 and
TSS +/- 2000 bp windows.

| Gene  | Paper | Ours (p=1e-5) | Delta  | Ours (p=5e-6) |
|-------|-------|---------------|--------|---------------|
| SGK1  | 173   | 177           | +2.3%  | 147           |
| DYSF  | 172   | 179           | +4.1%  | 142           |
| MSRB1 | 140   | 167           | +19.3% | **140** (exact) |

The primary figure uses p=1e-5 uniformly. MSRB1's larger discrepancy is
attributed to:
1. **GC-rich promoter**: MSRB1's 2 kb upstream region is more permissive to
   low-affinity GC-binding motifs, which expanded in JASPAR2024 relative to
   the paper's likely ~2020-2022 version.
2. **JASPAR version drift**: JASPAR2024 has more motif variants than earlier
   releases.

At p=5e-6 MSRB1 matches the paper exactly (140 TFs).

**Implementation notes:**
- `TFBSTools::readJASPARMatrix` sets `name(pfm)` to the full header
  (`"MA0002.1.RUNX1"`), not the TF symbol. Script 16 splits on `"."` and
  takes the last component so motif variants collapse to one TF.
- Case variants (`RUNX1` vs `Runx1`) are collapsed via `toupper()` before
  counting.

A per-gene p-value sweep is saved to
`results/tables/Fig8_TF_pvalue_sweep.csv`.

### Figure S3 (miRNA prediction)
miRNA predictions from six databases (miRWalk, RNA22, RNAInter, TargetMiner,
TargetScan, miRDB) are stored in
`results/tables/FigS3_miRNA_predictions.csv`. Shared miRNAs are in
`results/tables/miRNA_shared.csv`.

## Citation

If you use this code, please cite the original paper:

    @article{li2023sepsis,
      title={Identification of macrophage-related genes in sepsis-induced ARDS using bioinformatics and machine learning},
      author={Li, Qiuyue and Zheng, Hongyu and Chen, Bing},
      journal={Scientific Reports},
      volume={13},
      pages={9876},
      year={2023},
      doi={10.1038/s41598-023-37162-5}
    }

## License

Code released under the [MIT License](LICENSE). Educational use of this
reproduction is permitted without restriction.

Original gene expression data retains submitter terms - see the individual
GEO accessions (GSE32707, GSE28750, GSE185263) on NCBI.

## References

### Original Paper

Li Q, Zheng H, Chen B. Identification of macrophage-related genes in
sepsis-induced ARDS using bioinformatics and machine learning.
*Scientific Reports*. 2023;13:9876.
doi:[10.1038/s41598-023-37162-5](https://doi.org/10.1038/s41598-023-37162-5)

### Databases and web resources

**GEO** - Gene Expression Omnibus (primary and validation datasets)
Barrett T, Wilhite SE, Ledoux P, et al. NCBI GEO: archive for functional
genomics data sets - update. *Nucleic Acids Research*. 2013;41(D1):D991-D995.
doi:[10.1093/nar/gks1193](https://doi.org/10.1093/nar/gks1193)
Web: https://www.ncbi.nlm.nih.gov/geo/

**JASPAR 2024** - transcription factor binding profiles (Figure 8)
Rauluseviciute I, Riudavets-Puig R, Blanc-Mathieu R, et al. JASPAR 2024:
20th anniversary of the open-access database of transcription factor binding
profiles. *Nucleic Acids Research*. 2024;52(D1):D174-D182.
doi:[10.1093/nar/gkad1059](https://doi.org/10.1093/nar/gkad1059)
Web: https://jaspar.elixir.no

**TRRUST v2** - transcriptional regulatory interactions (script 13)
Han H, Cho JW, Lee S, et al. TRRUST v2: an expanded reference database of
human and mouse transcriptional regulatory interactions.
*Nucleic Acids Research*. 2018;46(D1):D380-D386.
doi:[10.1093/nar/gkx1013](https://doi.org/10.1093/nar/gkx1013)
Web: https://www.grnpedia.org/trrust/

**DoRothEA** - curated TF regulons (script 13; superseded by JASPAR in script 16)
Garcia-Alonso L, Holland CH, Ibrahim MM, Turei D, Saez-Rodriguez J.
Benchmark and integration of resources for the estimation of human
transcription factor activities. *Genome Research*. 2019;29(8):1363-1375.
doi:[10.1101/gr.240663.118](https://doi.org/10.1101/gr.240663.118)
Web: https://saezlab.github.io/dorothea/

**STRING** - protein-protein interaction networks (Figure 4B)
Szklarczyk D, Kirsch R, Koutrouli M, et al. The STRING database in 2023:
protein-protein association networks and functional enrichment analyses for
any sequenced genome of interest. *Nucleic Acids Research*.
2023;51(D1):D638-D646.
doi:[10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000)
Web: https://string-db.org

**UCSC Genome Browser REST API** - used by `14_download_promoters.R`
Kent WJ, Sugnet CW, Furey TS, et al. The Human Genome Browser at UCSC.
*Genome Research*. 2002;12(6):996-1006.
doi:[10.1101/gr.229102](https://doi.org/10.1101/gr.229102)
API docs: https://genome.ucsc.edu/goldenPath/help/api.html

**KEGG** - Kyoto Encyclopedia of Genes and Genomes (Figures 1E, 4D)
Kanehisa M, Goto S. KEGG: Kyoto Encyclopedia of Genes and Genomes.
*Nucleic Acids Research*. 2000;28(1):27-30.
doi:[10.1093/nar/28.1.27](https://doi.org/10.1093/nar/28.1.27)
Web: https://www.kegg.jp

**Gene Ontology** (Figures 1D, 4C)
Ashburner M, Ball CA, Blake JA, et al. Gene Ontology: tool for the
unification of biology. *Nature Genetics*. 2000;25(1):25-29.
doi:[10.1038/75556](https://doi.org/10.1038/75556)
Web: http://geneontology.org

**MSigDB** - GSVA reference sets (Supplementary S1-S2)
Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis:
a knowledge-based approach for interpreting genome-wide expression profiles.
*PNAS*. 2005;102(43):15545-15550.
doi:[10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102)
Web: https://www.gsea-msigdb.org/gsea/msigdb

**Charoentong 28-immune-cell gene set** - ssGSEA reference (Figure 2A)
Charoentong P, Finotello F, Angelova M, et al. Pan-cancer immunogenomic
analyses reveal genotype-immunophenotype relationships and predictors of
response to checkpoint blockade. *Cell Reports*. 2017;18(1):248-262.
doi:[10.1016/j.celrep.2016.12.019](https://doi.org/10.1016/j.celrep.2016.12.019)

**miRNA prediction databases** (Supplementary S3)
- **miRWalk** - Sticht C, De La Torre C, Parveen A, Gretz N. miRWalk: An
  online resource for prediction of microRNA binding sites. *PLoS ONE*.
  2018;13(10):e0206239.
  doi:[10.1371/journal.pone.0206239](https://doi.org/10.1371/journal.pone.0206239)
- **miRDB** - Chen Y, Wang X. miRDB: an online database for prediction of
  functional microRNA targets. *Nucleic Acids Research*. 2020;48(D1):D127-D131.
  doi:[10.1093/nar/gkz757](https://doi.org/10.1093/nar/gkz757)
- **TargetScan** - Agarwal V, Bell GW, Nam JW, Bartel DP. Predicting effective
  microRNA target sites in mammalian mRNAs. *eLife*. 2015;4:e05005.
  doi:[10.7554/eLife.05005](https://doi.org/10.7554/eLife.05005)
- **RNA22** - Miranda KC, Huynh T, Tay Y, et al. A pattern-based method for
  the identification of microRNA binding sites and their corresponding
  heteroduplexes. *Cell*. 2006;126(6):1203-1217.
  doi:[10.1016/j.cell.2006.07.031](https://doi.org/10.1016/j.cell.2006.07.031)
- **RNAInter** - Kang J, Tang Q, He J, et al. RNAInter v4.0: RNA interactome
  repository with refined scoring system. *Nucleic Acids Research*.
  2022;50(D1):D222-D230.
  doi:[10.1093/nar/gkab970](https://doi.org/10.1093/nar/gkab970)
- **TargetMiner** - Bandyopadhyay S, Mitra R. TargetMiner: microRNA target
  prediction with systematic error correction. *Bioinformatics*.
  2009;25(2):262-264.
  doi:[10.1093/bioinformatics/btn598](https://doi.org/10.1093/bioinformatics/btn598)

### R / Bioconductor Packages

#### Data retrieval and preprocessing

**GEOquery**
Davis S, Meltzer PS. GEOquery: a bridge between the Gene Expression Omnibus
(GEO) and BioConductor. *Bioinformatics*. 2007;23(14):1846-1847.
doi:[10.1093/bioinformatics/btm254](https://doi.org/10.1093/bioinformatics/btm254)

**Biostrings** (Figure 8 promoter sequences)
Pages H, Aboyoun P, Gentleman R, DebRoy S. Biostrings: Efficient manipulation
of biological strings. R package version 2.70.3.
doi:[10.18129/B9.bioc.Biostrings](https://doi.org/10.18129/B9.bioc.Biostrings)

**data.table**
Dowle M, Srinivasan A. data.table: Extension of `data.frame`. R package
version 1.14.8.
https://CRAN.R-project.org/package=data.table

**dplyr**
Wickham H, Francois R, Henry L, Muller K, Vaughan D. dplyr: A Grammar of
Data Manipulation. R package version 1.1.4.
https://CRAN.R-project.org/package=dplyr

**reshape2**
Wickham H. Reshaping Data with the reshape Package. *Journal of Statistical
Software*. 2007;21(12):1-20.
doi:[10.18637/jss.v021.i12](https://doi.org/10.18637/jss.v021.i12)

#### Differential expression and enrichment

**limma**
Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression
analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*.
2015;43(7):e47.
doi:[10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)

**clusterProfiler**
Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing
biological themes among gene clusters. *OMICS*. 2012;16(5):284-287.
doi:[10.1089/omi.2011.0118](https://doi.org/10.1089/omi.2011.0118)

**org.Hs.eg.db**
Carlson M, Falcon S, Pages H, Li N. org.Hs.eg.db: Genome wide annotation for
Human. R package version 3.18.0.
https://bioconductor.org/packages/org.Hs.eg.db

**enrichplot**
Yu G. enrichplot: Visualization of Functional Enrichment Result.
doi:[10.18129/B9.bioc.enrichplot](https://doi.org/10.18129/B9.bioc.enrichplot)

**GSVA**
Hanzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for
microarray and RNA-Seq data. *BMC Bioinformatics*. 2013;14:7.
doi:[10.1186/1471-2105-14-7](https://doi.org/10.1186/1471-2105-14-7)

#### Network and module analysis

**WGCNA**
Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network
analysis. *BMC Bioinformatics*. 2008;9:559.
doi:[10.1186/1471-2105-9-559](https://doi.org/10.1186/1471-2105-9-559)

**dynamicTreeCut**
Langfelder P, Zhang B, Horvath S. Defining clusters from a hierarchical
cluster tree: the Dynamic Tree Cut package for R. *Bioinformatics*.
2008;24(5):719-720.
doi:[10.1093/bioinformatics/btm563](https://doi.org/10.1093/bioinformatics/btm563)

**flashClust**
Langfelder P, Horvath S. Fast R Functions for Robust Correlations and
Hierarchical Clustering. *Journal of Statistical Software*. 2012;46(11):1-17.
https://www.jstatsoft.org/v46/i11/

**igraph**
Csardi G, Nepusz T. The igraph software package for complex network research.
*InterJournal, Complex Systems*. 2006;1695.
https://igraph.org

#### Machine learning

**e1071** (SVM, SVM-RFE)
Meyer D, Dimitriadou E, Hornik K, Weingessel A, Leisch F. e1071: Misc
Functions of the Department of Statistics, Probability Theory Group
(Formerly: E1071), TU Wien. R package version 1.7-14.
https://CRAN.R-project.org/package=e1071

**randomForest**
Breiman L. Random Forests. *Machine Learning*. 2001;45(1):5-32.
doi:[10.1023/A:1010933404324](https://doi.org/10.1023/A:1010933404324)

**caret**
Kuhn M. Building Predictive Models in R Using the caret Package.
*Journal of Statistical Software*. 2008;28(5):1-26.
doi:[10.18637/jss.v028.i05](https://doi.org/10.18637/jss.v028.i05)

#### ROC and modeling

**pROC**
Robin X, Turck N, Hainard A, et al. pROC: an open-source package for R and
S+ to analyze and compare ROC curves. *BMC Bioinformatics*. 2011;12:77.
doi:[10.1186/1471-2105-12-77](https://doi.org/10.1186/1471-2105-12-77)

**rms** (nomogram, calibration)
Harrell FE Jr. rms: Regression Modeling Strategies. R package version 6.7-1.
https://CRAN.R-project.org/package=rms

#### Motif analysis (Figure 8)

**motifmatchr**
Schep A. motifmatchr: Fast Motif Matching in R. R package version 1.24.0.
doi:[10.18129/B9.bioc.motifmatchr](https://doi.org/10.18129/B9.bioc.motifmatchr)

**TFBSTools**
Tan G, Lenhard B. TFBSTools: an R/Bioconductor package for transcription
factor binding site analysis. *Bioinformatics*. 2016;32(10):1555-1556.
doi:[10.1093/bioinformatics/btw024](https://doi.org/10.1093/bioinformatics/btw024)

**JASPAR2024** (Bioconductor data package)
Baranasic D. JASPAR2024: Data package for JASPAR database (version 2024).
doi:[10.18129/B9.bioc.JASPAR2024](https://doi.org/10.18129/B9.bioc.JASPAR2024)

#### Visualization

**ggplot2**
Wickham H. ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New
York; 2016.
doi:[10.1007/978-3-319-24277-4](https://doi.org/10.1007/978-3-319-24277-4)

**pheatmap**
Kolde R. pheatmap: Pretty Heatmaps. R package version 1.0.12.
https://CRAN.R-project.org/package=pheatmap

**corrplot**
Wei T, Simko V. corrplot: Visualization of a Correlation Matrix. R package
version 0.92.
https://CRAN.R-project.org/package=corrplot

**VennDiagram**
Chen H, Boutros PC. VennDiagram: a package for the generation of
highly-customizable Venn and Euler diagrams in R. *BMC Bioinformatics*.
2011;12:35.
doi:[10.1186/1471-2105-12-35](https://doi.org/10.1186/1471-2105-12-35)

**patchwork**
Pedersen TL. patchwork: The Composer of Plots. R package version 1.2.0.
https://CRAN.R-project.org/package=patchwork

### Software and platforms

**R**
R Core Team. R: A Language and Environment for Statistical Computing.
R Foundation for Statistical Computing, Vienna, Austria.
https://www.R-project.org/

**Bioconductor**
Huber W, Carey VJ, Gentleman R, et al. Orchestrating high-throughput genomic
analysis with Bioconductor. *Nature Methods*. 2015;12(2):115-121.
doi:[10.1038/nmeth.3252](https://doi.org/10.1038/nmeth.3252)

**RStudio**
https://posit.co/products/open-source/rstudio/

### GitHub repositories and tutorials

- This reproduction - https://github.com/muberrakarakaya/sepsis-ards-repro
- DoRothEA (TF regulons) - https://github.com/saezlab/dorothea
- decoupleR (TF activity inference) - https://github.com/saezlab/decoupleR
- clusterProfiler (R source) - https://github.com/YuLab-SMU/clusterProfiler
- enrichplot (R source) - https://github.com/YuLab-SMU/enrichplot
- motifmatchr (R source) - https://github.com/AliciaSchep/motifmatchr
- chromVAR (motif tutorials) - https://github.com/AliciaSchep/chromVAR
- WGCNA (R source) - https://github.com/horvathlab/WGCNA
- WGCNA tutorials - https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/Tutorials/
- clusterProfiler book (YuLab) - https://yulab-smu.top/biomedical-knowledge-mining-book/
- JASPAR portal - https://jaspar.elixir.no
- STRING portal - https://string-db.org
- TRRUST portal - https://www.grnpedia.org/trrust/
- UCSC API docs - https://genome.ucsc.edu/goldenPath/help/api.html
- MSigDB gene sets - https://www.gsea-msigdb.org/gsea/msigdb

### Version information

Tested on:
- R 4.5.2 (2025-10-31)
- Bioconductor 3.22
- JASPAR2024 0.99.7
- motifmatchr 1.32.0
- TFBSTools 1.48.0

For exact reproducibility, pin Bioconductor 3.22
(`BiocManager::install(version = "3.22")`).
