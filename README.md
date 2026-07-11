# RNA-seq Analysis: Dexamethasone Effect on Airway Smooth Muscle Cells

## Overview
This project performs a complete differential expression analysis on a published 
RNA-seq dataset using DESeq2 in R. The analysis identifies genes that are 
significantly up or downregulated in human airway smooth muscle cells in response 
to dexamethasone treatment.

## Dataset
- **Source:** Bioconductor `airway` package
- **Experiment:** Human airway smooth muscle cells treated with dexamethasone
- **Samples:** 8 samples across 4 donor cell lines (treated vs untreated)
- **Original paper:** Himes et al. (2014), PLOS ONE

## Analysis Pipeline
1. Data loading and quality exploration
2. Low count gene filtering
3. DESeq2 differential expression analysis
4. Results extraction and annotation
5. Visualization — volcano plot, PCA plot, heatmap

## Key Results
- 528 significantly upregulated genes (padj < 0.05, log2FC > 1)
- 482 significantly downregulated genes (padj < 0.05, log2FC < -1)
- Top hits include DUSP1, SPARCL1, GPX3, KLF15 — consistent with known glucocorticoid response genes

## Visualizations

### Volcano Plot
![Volcano Plot](volcano_plot.png)

### PCA Plot
![PCA Plot](pca_plot.png)

### Heatmap
![Heatmap](heatmap.png)

## Requirements
- R (>= 4.0)
- DESeq2
- airway
- ggplot2
- ggrepel
- pheatmap

## How to Run
1. Clone this repository
2. Open `rna_seq_project.R` in RStudio
3. Set working directory to the project folder
4. Run `rna_seq_project.R` first, then `visualization.R`

## Author
Gautham | B.Tech Biotechnology
