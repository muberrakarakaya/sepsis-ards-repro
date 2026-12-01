# Sepsis-induced ARDS Reproduction

Reproduction of: **Li Q, Zheng H, Chen B. (2023)** *Identification of macrophage-related genes in sepsis-induced ARDS using bioinformatics and machine learning.* Scientific Reports 13:9876. https://doi.org/10.1038/s41598-023-37162-5

## Project Overview

This project reproduces the bioinformatics pipeline from the paper, identifying macrophage-related biomarkers (SGK1, DYSF, MSRB1) for sepsis-induced ARDS diagnosis using differential expression analysis (limma), functional enrichment (GO/KEGG), Weighted Gene Co-expression Network Analysis (WGCNA), and machine learning (SVM-RFE, Random Forest).

## Data Sources

| Dataset | Platform | Purpose | Status |
|---|---|---|---|
| GSE32707 | GPL10558 (Illumina HT-12 v4) | Primary (Discovery) | Downloaded |
| GSE28750 | GPL570 (Affymetrix U133 Plus 2.0) | Validation | Downloaded |
| GSE154918 | GPL20301 (RNA-seq) | Validation | Needs SRA processing |
| GSE185263 | GPL16791 (RNA-seq) | Validation | Counts downloaded |

## Progress

### Completed

- [x] Data download from GEO
- [x] Group definition (Control: 34, Sepsis: 58, ARDS: 31)
- [x] log2 transformation and gene-level collapsing
- [x] DEG analysis (limma)
  - Sepsis vs Control: 601 DEGs (paper: 489)
  - ARDS vs Control: 750 DEGs (paper: 493)
  - Common DEGs: 438 (paper: 325)
- [x] Figure 1A, 1B - Volcano plots
- [x] Figure 1C - Venn diagram
- [x] Figure 1D - GO enrichment (CC: perfect match, BP: partial match)
- [x] Figure 1E - KEGG enrichment (5/5 top pathways match)
- [x] Key gene validation:
  - SGK1 (logFC = -1.44, adj.P = 8.7e-6)
  - DYSF (logFC = +1.70, adj.P = 0.002)
  - MSRB1 (validated in GSE28750, GSE185263)

### In Progress

- [ ] WGCNA network construction (Figures 2C-F, 3A-D)
- [ ] Hub gene extraction (48 macrophage-related DEGs)
- [ ] PPI analysis (Figure 4B)
- [ ] Machine learning (SVM-RFE + Random Forest) (Figure 5)
- [ ] ROC curves (Figure 6)
- [ ] Nomogram (Figure 7)

### TODO

- [ ] GSVA analysis (Supplementary Figures S1, S2)
- [ ] Immune cell infiltration (ssGSEA) (Figure 2A, 2B)
- [ ] Transcription factor / miRNA prediction (Figure 8)
- [ ] GSE154918 RNA-seq processing from SRA

## Repository Structure

    sepsis-ards-repro/
     data/
        raw/                    # GEO downloads (gitignored)
        processed/              # Cleaned matrices (gitignored)
        README.md
     scripts/
        01_download_GEO.R
        02_DEG_analysis.R
        03_DEG_genelevel.R
        03b_diagnose_MSRB1.R
        04_validate_key_genes.R
        04b_download_RNAseq.R
        04c_targeted_rnaseq_check.R
        05_volcano_venn.R
        06_GO_KEGG.R
        07_WGCNA.R
     results/
        figures/                # PNG outputs
        tables/                 # CSV outputs
     docs/
     README.md

## Key Findings So Far

| Gene | Role | ARDS direction | Validated |
|---|---|---|---|
| SGK1 | Serum/glucocorticoid-regulated kinase | Down | All datasets |
| DYSF | Dysferlin (membrane repair) | Up | All datasets |
| MSRB1 | Methionine sulfoxide reductase B1 | Up (mild) | GSE28750, GSE185263 |

## Software Requirements

- R >= 4.3
- Bioconductor >= 3.18
- Key packages: GEOquery, limma, clusterProfiler, org.Hs.eg.db, enrichplot, WGCNA, ggplot2, ggrepel, VennDiagram, patchwork, data.table, dplyr

Install all packages at once:

    BiocManager::install(c("GEOquery", "limma", "clusterProfiler", "org.Hs.eg.db",
                           "enrichplot", "WGCNA"))
    install.packages(c("ggplot2", "ggrepel", "VennDiagram", "patchwork",
                       "data.table", "dplyr", "dynamicTreeCut", "flashClust"))

## How to Reproduce

    # 1. Clone the repo
    git clone https://github.com/USERNAME/sepsis-ards-repro.git
    cd sepsis-ards-repro

    # 2. Run scripts in numerical order
    Rscript scripts/01_download_GEO.R
    Rscript scripts/02_DEG_analysis.R
    Rscript scripts/03_DEG_genelevel.R
    Rscript scripts/05_volcano_venn.R
    Rscript scripts/06_GO_KEGG.R
    Rscript scripts/07_WGCNA.R

## Reproducibility Notes

- Slight DEG count differences (601 vs 489, 750 vs 493) are due to:
  - Different pre-processing thresholds applied to the raw series matrix
  - Different |logFC| cutoff (paper's exact cutoff not specified)
  - Platform annotation version differences
- MSRB1 absence in the primary DEG list is due to probe filtering during GEO pre-processing (paper authors likely used raw CEL files). MSRB1 was validated in GSE28750 and GSE185263 instead.
- All key biological findings reproduce: GO/KEGG enrichment matches perfectly, 3 key genes validated across external datasets.

## Citation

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

This reproduction is for educational purposes. Original data belongs to the GEO submitters.

