# RNA-seq Visualization
# Started: 11/7/2026

# ── Setup ──────────────────────────────────────────────────────────────────────

library(DESeq2)
library(airway)
library(ggplot2)
library(ggrepel)
library(pheatmap)

# ── Recreate DESeq2 object ─────────────────────────────────────────────────────

data("airway")
keep <- rowSums(assay(airway)) > 0
airway_filtered <- airway[keep, ]
dds <- DESeqDataSet(airway_filtered, design = ~ cell + dex)
dds <- DESeq(dds)

# ── Load results ───────────────────────────────────────────────────────────────

results_df <- read.csv("deseq2_results.csv", row.names = 1)

# ── Volcano Plot ───────────────────────────────────────────────────────────────

# classify genes by significance
results_df$significance <- "Not Significant"
results_df$significance[results_df$padj < 0.05 & results_df$log2FoldChange > 1] <- "Upregulated"
results_df$significance[results_df$padj < 0.05 & results_df$log2FoldChange < -1] <- "Downregulated"
results_df$significance[is.na(results_df$padj)] <- "Not Tested"

# prepare plot data
volcano_data <- results_df[!is.na(results_df$padj), ]
volcano_data$neg_log10_padj <- -log10(volcano_data$padj)
top_genes <- head(volcano_data[order(volcano_data$padj), ], 10)

# build plot
volcano_plot <- ggplot(volcano_data, aes(x = log2FoldChange,
                                         y = neg_log10_padj,
                                         color = significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(
    "Upregulated"     = "#E41A1C",
    "Downregulated"   = "#377EB8",
    "Not Significant" = "grey60",
    "Not Tested"      = "grey90"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", linewidth = 0.5) +
  geom_text_repel(data = top_genes, aes(label = gene_name), size = 3, max.overlaps = 20) +
  labs(
    title    = "Differential Expression: Dexamethasone vs Untreated",
    subtitle = "Human Airway Smooth Muscle Cells",
    x        = "Log2 Fold Change",
    y        = "-Log10 Adjusted P-value",
    color    = "Significance"
  ) +
  theme_bw() +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )
volcano_plot

ggsave("volcano_plot.png", plot = volcano_plot, width = 10, height = 8, dpi = 300)

# ── PCA Plot ───────────────────────────────────────────────────────────────────

vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = c("dex", "cell"), returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2,
                                 color = dex,
                                 shape = cell,
                                 label = name)) +
  geom_point(size = 4) +
  geom_text_repel(size = 3) +
  scale_color_manual(values = c("untrt" = "#377EB8", "trt" = "#E41A1C")) +
  labs(
    title    = "PCA Plot: Sample Clustering by Treatment",
    subtitle = "Human Airway Smooth Muscle Cells",
    x        = paste0("PC1: ", percentVar[1], "% variance"),
    y        = paste0("PC2: ", percentVar[2], "% variance"),
    color    = "Treatment",
    shape    = "Cell Line"
  ) +
  theme_bw() +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )
pca_plot

ggsave("pca_plot.png", plot = pca_plot, width = 10, height = 8, dpi = 300)

# ── Heatmap ────────────────────────────────────────────────────────────────────

top20 <- head(results_df[!is.na(results_df$padj), ], 20)
normalized_counts <- counts(dds, normalized = TRUE)
top20_counts <- normalized_counts[rownames(top20), ]
rownames(top20_counts) <- top20$gene_name

annotation_col <- data.frame(
  Treatment = colData(dds)$dex,
  CellLine  = colData(dds)$cell,
  row.names = colnames(top20_counts)
)

heatmap_plot <- pheatmap(
  log2(top20_counts + 1),
  annotation_col = annotation_col,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "row",
  color          = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
  main           = "Top 20 Differentially Expressed Genes",
  fontsize_row   = 9,
  fontsize_col   = 8,
  show_colnames  = TRUE,
  filename       = "heatmap.png",
  width          = 12,
  height         = 10
)
heatmap_plot
