# ============================================================
# scATAC-seq analysis pipeline using Signac
# ============================================================

suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(tidyverse)
  library(GenomicRanges)
  library(patchwork)
})

source("R/utils_multiomics_R.R")

metadata_csv <- "data/metadata/multiomics_sample_sheet.csv"
atac_dir <- "results/03_cellranger_arc"
output_dir <- "results/R_scatac_signac"

create_dir(output_dir)

metadata <- read_metadata(metadata_csv)
atac_meta <- metadata %>% filter(tolower(assay) %in% c("scatac", "single_cell_atac", "multiome", "rna+atac"))

objects <- list()

for (i in seq_len(nrow(atac_meta))) {
  sample_id <- atac_meta$sample_id[i]

  peak_matrix <- file.path(atac_dir, "multiome_arc_run", "outs", "filtered_feature_bc_matrix")
  fragments <- file.path(atac_dir, "multiome_arc_run", "outs", "atac_fragments.tsv.gz")

  if (!dir.exists(peak_matrix) || !file.exists(fragments)) {
    next
  }

  counts <- Read10X(peak_matrix)
  if (is.list(counts) && "Peaks" %in% names(counts)) {
    peak_counts <- counts$Peaks
  } else {
    peak_counts <- counts
  }

  chrom_assay <- CreateChromatinAssay(
    counts = peak_counts,
    sep = c(":", "-"),
    fragments = fragments,
    min.cells = 10,
    min.features = 200
  )

  obj <- CreateSeuratObject(counts = chrom_assay, assay = "peaks", project = sample_id)
  obj$sample_id <- sample_id
  obj$group <- atac_meta$group[i]
  obj$batch <- atac_meta$batch[i]

  obj <- NucleosomeSignal(obj)
  obj <- TSSEnrichment(obj)
  obj$pct_reads_in_peaks <- obj$peak_region_fragments / obj$passed_filters * 100

  obj <- subset(obj, subset = peak_region_fragments > 1000 & TSS.enrichment > 2 & nucleosome_signal < 4)

  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj, min.cutoff = "q0")
  obj <- RunSVD(obj)
  obj <- RunUMAP(obj, reduction = "lsi", dims = 2:30)
  obj <- FindNeighbors(obj, reduction = "lsi", dims = 2:30)
  obj <- FindClusters(obj, resolution = 0.5)

  objects[[sample_id]] <- obj
}

if (length(objects) == 0) {
  stop("No scATAC/ARC matrices found. Edit paths in the template.")
}

combined <- objects[[1]]

p1 <- DimPlot(combined, reduction = "umap", group.by = "seurat_clusters", label = TRUE) + ggtitle("scATAC clusters")
p2 <- DimPlot(combined, reduction = "umap", group.by = "group") + ggtitle("scATAC by group")

save_plot(p1, file.path(output_dir, "scatac_umap_clusters.png"), width = 7, height = 6)
save_plot(p2, file.path(output_dir, "scatac_umap_group.png"), width = 7, height = 6)

saveRDS(combined, file.path(output_dir, "scatac_signac_object.rds"))

message("scATAC Signac pipeline finished.")
