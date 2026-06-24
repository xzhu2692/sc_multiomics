# ============================================================
# Cross-omics integration and visualization
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(pheatmap)
  library(corrplot)
})

source("R/utils_multiomics_R.R")

correlation_csv <- "results/integration/cross_omics_correlations.csv"
output_dir <- "results/R_cross_omics_integration"

create_dir(output_dir)

if (file.exists(correlation_csv)) {
  corr <- read.csv(correlation_csv, check.names = FALSE)

  top <- corr %>%
    arrange(fdr) %>%
    head(50)

  write.csv(top, file.path(output_dir, "top_cross_omics_correlations.csv"), row.names = FALSE)

  p <- ggplot(top, aes(x = spearman_r, y = -log10(fdr + 1e-300), color = paste(omics_1, omics_2, sep = "_"))) +
    geom_point(alpha = 0.8) +
    theme_classic() +
    labs(title = "Top cross-omics correlations", x = "Spearman correlation", y = "-log10 FDR", color = "Omics pair")

  save_plot(p, file.path(output_dir, "cross_omics_correlation_plot.png"), width = 8, height = 6)
}

message("Cross-omics integration visualization finished.")
