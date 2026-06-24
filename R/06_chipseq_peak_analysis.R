# ============================================================
# ChIP-seq peak matrix and differential binding template
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(pheatmap)
})

source("R/utils_multiomics_R.R")

peak_count_file <- "results/06_chipseq/consensus/consensus_peak_counts.tsv"
metadata_csv <- "data/metadata/multiomics_sample_sheet.csv"
output_dir <- "results/R_chipseq_peak_analysis"

group_col <- "group"
case_group <- "Case"
control_group <- "Control"

create_dir(output_dir)

peaks <- read.delim(peak_count_file, header = FALSE, check.names = FALSE)
n_sample_cols <- ncol(peaks) - 3
colnames(peaks) <- c("chrom", "start", "end", paste0("sample_", seq_len(n_sample_cols)))
peaks$peak_id <- paste0(peaks$chrom, ":", peaks$start, "-", peaks$end)

count_mat <- as.matrix(peaks[, paste0("sample_", seq_len(n_sample_cols)), drop = FALSE])
rownames(count_mat) <- peaks$peak_id

metadata <- read_metadata(metadata_csv) %>%
  filter(tolower(assay) %in% c("chipseq", "chip-seq", "cuttag", "cutandtag"))

if (nrow(metadata) == ncol(count_mat)) {
  colnames(count_mat) <- metadata$sample_id
} else {
  metadata <- data.frame(sample_id = colnames(count_mat), group = rep(c(control_group, case_group), length.out = ncol(count_mat)))
}

metadata[[group_col]] <- factor(metadata[[group_col]], levels = c(control_group, case_group))

dds <- DESeqDataSetFromMatrix(
  countData = round(count_mat),
  colData = metadata,
  design = as.formula(paste0("~ ", group_col))
)

dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c(group_col, case_group, control_group))
res_df <- as.data.frame(res) %>%
  rownames_to_column("peak_id") %>%
  arrange(padj)

write.csv(res_df, file.path(output_dir, "chipseq_differential_peaks.csv"), row.names = FALSE)

p <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj + 1e-300))) +
  geom_point(alpha = 0.6) +
  theme_classic() +
  labs(title = "Differential ChIP-seq peaks", x = "log2 fold change", y = "-log10 FDR")

save_plot(p, file.path(output_dir, "chipseq_differential_peak_volcano.png"), width = 7, height = 6)

message("ChIP-seq peak analysis finished.")
