# ============================================================
# Bulk RNA-seq differential expression using DESeq2
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(pheatmap)
})

source("R/utils_multiomics_R.R")

counts_file <- "results/05_bulk_rnaseq/gene_counts.txt"
metadata_csv <- "data/metadata/multiomics_sample_sheet.csv"
output_dir <- "results/R_bulk_rnaseq_deseq2"

group_col <- "group"
case_group <- "Case"
control_group <- "Control"

create_dir(output_dir)

counts_raw <- read.delim(counts_file, comment.char = "#", check.names = FALSE)
metadata <- read_metadata(metadata_csv) %>%
  filter(tolower(assay) %in% c("bulk_rnaseq", "rnaseq", "bulk_rna"))

count_cols <- grep(".bam$", colnames(counts_raw), value = TRUE)
counts <- counts_raw[, count_cols, drop = FALSE]
rownames(counts) <- counts_raw$Geneid

colnames(counts) <- gsub(".Aligned.sortedByCoord.out.bam", "", basename(colnames(counts)))
colnames(counts) <- gsub(".bam", "", colnames(counts))

metadata <- metadata[match(colnames(counts), metadata$sample_id), ]
metadata[[group_col]] <- factor(metadata[[group_col]], levels = c(control_group, case_group))

dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts)),
  colData = metadata,
  design = as.formula(paste0("~ ", group_col))
)

dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c(group_col, case_group, control_group))
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  arrange(padj)

write.csv(res_df, file.path(output_dir, "bulk_rnaseq_deseq2_results.csv"), row.names = FALSE)

sig <- res_df %>% filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)

p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj + 1e-300))) +
  geom_point(alpha = 0.6) +
  theme_classic() +
  labs(title = "Bulk RNA-seq DESeq2 volcano plot", x = "log2 fold change", y = "-log10 FDR")

save_plot(p_volcano, file.path(output_dir, "bulk_rnaseq_volcano.png"), width = 7, height = 6)

vsd <- vst(dds, blind = FALSE)
top_genes <- head(res_df$gene_id, 50)
top_genes <- top_genes[top_genes %in% rownames(assay(vsd))]

png(file.path(output_dir, "bulk_rnaseq_top_gene_heatmap.png"), width = 1000, height = 900)
pheatmap(assay(vsd)[top_genes, ], scale = "row", main = "Top DE genes")
dev.off()

message("Bulk RNA-seq DESeq2 analysis finished.")
