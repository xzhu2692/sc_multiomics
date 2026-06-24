# ============================================================
# Common R utilities for single-cell multi-omics analysis
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
})

create_dir <- function(path) {
  # Create directory if it does not exist.
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
}

save_plot <- function(p, filename, width = 7, height = 5, dpi = 300) {
  # Save ggplot object.
  ggsave(filename = filename, plot = p, width = width, height = height, dpi = dpi)
}

read_metadata <- function(path) {
  # Read metadata CSV.
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}
