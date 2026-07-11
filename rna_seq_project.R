# RNA-seq Analysis Project
# Started - 8/7/2026

library(DESeq2)
library(airway)

# Load and explore data
data("airway")
colData(airway)
head(assay(airway))
summary(assay(airway))

# Filter low count genes
keep <- rowSums(assay(airway)) > 0
airway_filtered <- airway[keep, ]

# Create DESeq2 object
dds <- DESeqDataSet(airway_filtered, design = ~ cell + dex)

# Run analysis
dds <- DESeq(dds)

# Extract results
results <- results(dds, contrast = c("dex", "trt", "untrt"))
summary(results)

# Order by significance
results_ordered <- results[order(results$padj), ]

# Add gene names
results_df <- as.data.frame(results_ordered)
results_df$gene_name <- rowData(airway_filtered)[rownames(results_df), "symbol"]

# Save results
write.csv(results_df, "deseq2_results.csv", row.names = TRUE)