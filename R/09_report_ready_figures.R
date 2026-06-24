# ============================================================
# Report-ready figures for single-cell multi-omics project
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
})

source("R/utils_multiomics_R.R")

pipeline_qc_csv <- "results/report/pipeline_qc_summary.csv"
output_dir <- "results/R_report_figures"

create_dir(output_dir)

if (file.exists(pipeline_qc_csv)) {
  qc <- read.csv(pipeline_qc_csv, check.names = FALSE)

  p1 <- ggplot(qc, aes(x = assay)) +
    geom_bar() +
    theme_classic() +
    labs(title = "Assay composition", x = "Assay", y = "Number of samples") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  save_plot(p1, file.path(output_dir, "assay_composition.png"), width = 7, height = 5)
}

message("Report-ready figures generated.")
