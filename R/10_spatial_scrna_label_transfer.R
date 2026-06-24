# ============================================================
# scRNA reference to spatial transcriptomics label transfer template
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
})

source("R/utils_multiomics_R.R")

scrna_rds <- "results/R_scrna_seurat/scrna_seurat_object.rds"
spatial_rds <- "results/R_spatial/spatial_seurat_objects_list.rds"
output_dir <- "results/R_spatial_label_transfer"

create_dir(output_dir)

if (!file.exists(scrna_rds) || !file.exists(spatial_rds)) {
  stop("Required scRNA or spatial RDS files not found.")
}

reference <- readRDS(scrna_rds)
spatial_list <- readRDS(spatial_rds)

DefaultAssay(reference) <- "RNA"
reference <- NormalizeData(reference)
reference <- FindVariableFeatures(reference)
reference <- ScaleData(reference)
reference <- RunPCA(reference)

for (sample_id in names(spatial_list)) {
  query <- spatial_list[[sample_id]]

  anchors <- FindTransferAnchors(
    reference = reference,
    query = query,
    normalization.method = "SCT"
  )

  # This assumes reference has a cell_type column. Replace with seurat_clusters if needed.
  ref_labels <- if ("cell_type" %in% colnames(reference@meta.data)) reference$cell_type else reference$seurat_clusters

  predictions <- TransferData(
    anchorset = anchors,
    refdata = ref_labels,
    prediction.assay = TRUE
  )

  query[["predicted_cell_type"]] <- predictions

  saveRDS(query, file.path(output_dir, paste0(sample_id, "_spatial_label_transfer.rds")))

  p <- SpatialFeaturePlot(query, features = "predicted_cell_type.max")
  save_plot(p, file.path(output_dir, paste0(sample_id, "_label_transfer_score.png")), width = 8, height = 7)
}

message("Spatial label transfer template finished.")
