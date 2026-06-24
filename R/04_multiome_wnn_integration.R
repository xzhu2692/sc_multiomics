# ============================================================
# Multiome RNA + ATAC WNN integration using Seurat and Signac
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(tidyverse)
  library(patchwork)
})

source("R/utils_multiomics_R.R")

arc_outs <- "results/03_cellranger_arc/multiome_arc_run/outs"
output_dir <- "results/R_multiome_wnn"

create_dir(output_dir)

gex_atac_dir <- file.path(arc_outs, "filtered_feature_bc_matrix")
fragments <- file.path(arc_outs, "atac_fragments.tsv.gz")

if (!dir.exists(gex_atac_dir)) {
  stop("Cell Ranger ARC filtered_feature_bc_matrix not found.")
}

counts <- Read10X(gex_atac_dir)

rna_counts <- counts$`Gene Expression`
atac_counts <- counts$Peaks

obj <- CreateSeuratObject(counts = rna_counts, assay = "RNA")
obj[["ATAC"]] <- CreateChromatinAssay(
  counts = atac_counts,
  sep = c(":", "-"),
  fragments = fragments
)

# RNA processing.
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj)
obj <- ScaleData(obj)
obj <- RunPCA(obj, npcs = 50)

# ATAC processing.
DefaultAssay(obj) <- "ATAC"
obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = "q0")
obj <- RunSVD(obj)

# WNN integration.
obj <- FindMultiModalNeighbors(
  obj,
  reduction.list = list("pca", "lsi"),
  dims.list = list(1:30, 2:30)
)

obj <- RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap")
obj <- FindClusters(obj, graph.name = "wsnn", algorithm = 3, resolution = 0.5)

p <- DimPlot(obj, reduction = "wnn.umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle("WNN RNA + ATAC clusters")

save_plot(p, file.path(output_dir, "multiome_wnn_umap.png"), width = 7, height = 6)
saveRDS(obj, file.path(output_dir, "multiome_wnn_object.rds"))

message("Multiome WNN integration finished.")
