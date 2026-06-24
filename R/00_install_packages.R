# ============================================================
# Install R packages for single-cell multi-omics analysis
# ============================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "tidyverse",
  "ggplot2",
  "data.table",
  "Matrix",
  "patchwork",
  "cowplot",
  "ggpubr",
  "pheatmap",
  "corrplot",
  "RColorBrewer",
  "viridis",
  "remotes",
  "Seurat",
  "SeuratObject",
  "Signac",
  "harmony",
  "future",
  "glmGamPoi",
  "pROC",
  "caret",
  "randomForest"
)

bioc_packages <- c(
  "DESeq2",
  "edgeR",
  "limma",
  "clusterProfiler",
  "org.Hs.eg.db",
  "GenomicRanges",
  "IRanges",
  "rtracklayer",
  "ChIPseeker",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",
  "ComplexHeatmap",
  "VariantAnnotation",
  "MAST",
  "SingleCellExperiment",
  "scater",
  "scran"
)

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in cran_packages) {
  install_if_missing(pkg)
}

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

message("R package installation finished.")
