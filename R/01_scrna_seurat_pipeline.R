# ============================================================
# scRNA-seq analysis pipeline using Seurat
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
})

source("R/utils_multiomics_R.R")

metadata_csv <- "data/metadata/multiomics_sample_sheet.csv"
cellranger_dir <- "results/02_cellranger_scrna"
output_dir <- "results/R_scrna_seurat"

create_dir(output_dir)

metadata <- read_metadata(metadata_csv)
scrna_meta <- metadata %>% filter(tolower(assay) %in% c("scrna", "single_cell_rna"))

objects <- list()

for (i in seq_len(nrow(scrna_meta))) {
  sample_id <- scrna_meta$sample_id[i]
  mtx_dir <- file.path(cellranger_dir, sample_id, "outs", "filtered_feature_bc_matrix")

  if (!dir.exists(mtx_dir)) {
    next
  }

  counts <- Read10X(mtx_dir)
  obj <- CreateSeuratObject(counts = counts, project = sample_id, min.cells = 3, min.features = 200)
  obj$sample_id <- sample_id
  obj$group <- scrna_meta$group[i]
  obj$batch <- scrna_meta$batch[i]

  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & percent.mt < 20)

  objects[[sample_id]] <- obj
}

if (length(objects) == 0) {
  stop("No scRNA Cell Ranger matrices found.")
}

combined <- if (length(objects) == 1) objects[[1]] else merge(objects[[1]], y = objects[-1], add.cell.ids = names(objects))

combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 3000)
combined <- ScaleData(combined)
combined <- RunPCA(combined, npcs = 50)
combined <- FindNeighbors(combined, dims = 1:30)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(combined, dims = 1:30)

markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, file.path(output_dir, "scrna_cluster_markers.csv"), row.names = FALSE)

p1 <- DimPlot(combined, reduction = "umap", group.by = "seurat_clusters", label = TRUE) + ggtitle("scRNA clusters")
p2 <- DimPlot(combined, reduction = "umap", group.by = "group") + ggtitle("scRNA by group")

save_plot(p1, file.path(output_dir, "scrna_umap_clusters.png"), width = 7, height = 6)
save_plot(p2, file.path(output_dir, "scrna_umap_group.png"), width = 7, height = 6)

saveRDS(combined, file.path(output_dir, "scrna_seurat_object.rds"))

message("scRNA Seurat pipeline finished.")
