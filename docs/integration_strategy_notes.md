# Multi-omics integration strategy notes

## Same-cell integration

When RNA and ATAC are measured in the same cell, use methods such as:

- Seurat WNN
- Signac gene activity
- peak-to-gene links
- ArchR integration
- MOFA-style latent factor models

## Matched-sample integration

When modalities are measured on matched samples but not the same cells:

- pseudobulk aggregation by sample and cell type
- correlation across matched subjects
- differential feature overlap
- pathway-level integration
- sample-level latent factor models

## Spatial integration

For spatial transcriptomics:

- label transfer from scRNA reference
- deconvolution of spot composition
- spatial neighborhood enrichment
- spatially variable gene detection
- tissue-domain analysis

## Variant and epigenomic integration

For WES + RNA/ATAC/ChIP:

- variant burden vs expression programs
- mutated gene expression
- enhancer/promoter peak changes near differentially expressed genes
- TF binding changes and downstream targets
- allele-specific expression if phased data are available
