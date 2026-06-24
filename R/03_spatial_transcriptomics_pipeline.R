# ============================================================
# Spatial transcriptomics analysis using Seurat
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
})

source("R/utils_multiomics_R.R")

metadata_csv <- "data/metadata/multiomics_sample_sheet.csv"
spaceranger_dir <- "results/04_spaceranger_spatial"
output_dir <- "results/R_spatial"

create_dir(output_dir)

metadata <- read_metadata(metadata_csv)
spatial_meta <- metadata %>% filter(tolower(assay) %in% c("spatial", "visium", "spatial_transcriptomics"))

objects <- list()

for (i in seq_len(nrow(spatial_meta))) {
  sample_id <- spatial_meta$sample_id[i]
  sample_dir <- file.path(spaceranger_dir, sample_id, "outs")

  if (!dir.exists(sample_dir)) {
    next
  }

  obj <- Load10X_Spatial(data.dir = sample_dir)
  obj$sample_id <- sample_id
  obj$group <- spatial_meta$group[i]
  obj$batch <- spatial_meta$batch[i]

  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj, subset = nFeature_Spatial > 200 & percent.mt < 25)

  obj <- SCTransform(obj, assay = "Spatial", verbose = FALSE)
  obj <- RunPCA(obj, assay = "SCT", verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "pca", dims = 1:30)
  obj <- FindClusters(obj, resolution = 0.6)
  obj <- RunUMAP(obj, reduction = "pca", dims = 1:30)

  markers <- FindAllMarkers(obj, only.pos = TRUE)
  write.csv(markers, file.path(output_dir, paste0(sample_id, "_spatial_markers.csv")), row.names = FALSE)

  p1 <- SpatialDimPlot(obj, label = TRUE, label.size = 3) + ggtitle(sample_id)
  p2 <- DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE)

  save_plot(p1, file.path(output_dir, paste0(sample_id, "_spatial_clusters.png")), width = 8, height = 7)
  save_plot(p2, file.path(output_dir, paste0(sample_id, "_spatial_umap.png")), width = 7, height = 6)

  objects[[sample_id]] <- obj
}

if (length(objects) == 0) {
  stop("No Space Ranger outputs found.")
}

saveRDS(objects, file.path(output_dir, "spatial_seurat_objects_list.rds"))

message("Spatial transcriptomics pipeline finished.")
