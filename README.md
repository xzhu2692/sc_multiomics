# Single-Cell Multi-Omics Full Pipeline Code Template

This repository provides a complete research template for single-cell multi-omics analysis, including:

- single-cell RNA-seq
- single-cell ATAC-seq
- single-cell multiome RNA + ATAC
- spatial transcriptomics
- bulk RNA-seq
- ChIP-seq / CUT&Tag-like chromatin profiling
- whole-exome sequencing / exome variant analysis
- cross-omics integration
- pathway, motif, regulatory network, and clinical association analysis

All code comments are written in English.

## Major modules

### Raw data preprocessing

- BCL to FASTQ conversion
- FASTQ quality control with FastQC and MultiQC
- sample sheet and metadata organization
- reference genome preparation
- Cell Ranger / Cell Ranger ARC / Space Ranger wrapper templates
- STAR + featureCounts bulk RNA-seq workflow
- Bowtie2/BWA + MACS2 ChIP-seq workflow
- BWA/GATK-style WES preprocessing template

### Single-cell RNA-seq

- Seurat QC
- doublet detection template
- normalization
- variable feature selection
- PCA, UMAP, clustering
- marker gene detection
- cell-type annotation
- pseudobulk differential expression
- pathway enrichment
- trajectory analysis template
- cell-cell communication template

### Single-cell ATAC-seq

- Signac workflow
- fragment QC
- TSS enrichment
- nucleosome signal
- peak calling
- TF-IDF and LSI
- UMAP and clustering
- motif enrichment
- gene activity
- RNA + ATAC integration

### Spatial transcriptomics

- Space Ranger result loading
- spatial QC
- spatial feature plots
- spatial clustering
- integration with scRNA reference
- deconvolution template
- spatial marker analysis
- neighborhood analysis template

### Bulk RNA-seq

- STAR alignment
- featureCounts
- DESeq2 differential expression
- volcano plot
- heatmap
- GSEA-style pathway analysis template

### ChIP-seq / chromatin profiling

- adapter trimming
- alignment
- duplicate marking
- peak calling with MACS2
- consensus peak matrix
- differential binding template
- motif analysis placeholder
- peak annotation template

### Whole-exome sequencing

- alignment
- duplicate marking
- base recalibration template
- variant calling
- VCF filtering
- annotation placeholder
- tumor-normal somatic variant template
- variant matrix construction

### Multi-omics integration

- Seurat WNN RNA + ATAC
- MOFA-style factor analysis template
- cross-omics correlation
- regulatory links: peak-to-gene
- CNV/exome + expression integration
- ChIP-seq peak + scRNA target gene integration
- spatial + scRNA label transfer
- report-ready tables and figures

## Recommended project structure

```text
project/
├── data/
│   ├── raw_fastq/
│   ├── bcl/
│   ├── metadata/
│   │   ├── sample_metadata.csv
│   │   └── multiomics_sample_sheet.csv
│   ├── reference/
│   ├── scRNA/
│   ├── scATAC/
│   ├── spatial/
│   ├── bulk_RNAseq/
│   ├── ChIPseq/
│   └── WES/
├── results/
├── Bash/
├── Python/
├── R/
├── configs/
└── workflow/
```

## Example metadata

Save as `data/metadata/multiomics_sample_sheet.csv`.

```csv
sample_id,subject_id,assay,platform,fastq_dir,group,batch,reference
S001,P001,scRNA,10x,data/raw_fastq/S001,Control,Batch1,data/reference/refdata-gex-GRCh38
S002,P001,scATAC,10x,data/raw_fastq/S002,Control,Batch1,data/reference/refdata-atac-GRCh38
S003,P001,spatial,10x_visium,data/raw_fastq/S003,Control,Batch1,data/reference/refdata-gex-GRCh38
S004,P001,bulk_RNAseq,illumina,data/raw_fastq/S004,Control,Batch1,data/reference/genome.fa
S005,P001,ChIPseq,illumina,data/raw_fastq/S005,Control,Batch1,data/reference/genome.fa
S006,P001,WES,illumina,data/raw_fastq/S006,Control,Batch1,data/reference/genome.fa
```

## Environment

```bash
bash Bash/00_create_conda_env.sh
conda activate sc_multiomics_env
```

R packages:

```r
source("R/00_install_packages.R")
```

Some tools may require separate installation or large reference databases:

- Cell Ranger
- Cell Ranger ARC
- Space Ranger
- STAR
- featureCounts
- Bowtie2 / BWA
- Samtools
- Picard
- GATK
- MACS2
- bedtools
- FastQC / MultiQC
- Seurat / Signac / ArchR / DESeq2

## Typical workflow

### 1. FASTQ QC

```bash
bash Bash/01_fastq_qc_multiqc.sh configs/project_config.yaml
```

### 2. Run assay-specific preprocessing

```bash
bash Bash/02_cellranger_scrna_count.sh configs/project_config.yaml
bash Bash/03_cellranger_arc_multiome.sh configs/project_config.yaml
bash Bash/04_spaceranger_spatial_count.sh configs/project_config.yaml
bash Bash/05_bulk_rnaseq_star_featurecounts.sh configs/project_config.yaml
bash Bash/06_chipseq_alignment_peakcalling.sh configs/project_config.yaml
bash Bash/07_wes_alignment_variant_calling.sh configs/project_config.yaml
```

### 3. Run R analysis

```r
source("R/01_scrna_seurat_pipeline.R")
source("R/02_scatac_signac_pipeline.R")
source("R/03_spatial_transcriptomics_pipeline.R")
source("R/04_multiome_wnn_integration.R")
source("R/05_bulk_rnaseq_deseq2.R")
source("R/06_chipseq_peak_analysis.R")
source("R/07_wes_variant_summary.R")
source("R/08_cross_omics_integration.R")
source("R/09_report_ready_figures.R")
```

### 4. Python summary and integration tables

```bash
python Python/01_collect_pipeline_qc.py \
  --metadata data/metadata/multiomics_sample_sheet.csv \
  --results-dir results \
  --output results/report/pipeline_qc_summary.csv

python Python/02_merge_multiomics_feature_tables.py \
  --metadata data/metadata/multiomics_sample_sheet.csv \
  --output-dir results/integration

python Python/03_cross_omics_correlation.py \
  --expression results/integration/expression_matrix.csv \
  --peaks results/integration/peak_matrix.csv \
  --variants results/integration/variant_matrix.csv \
  --output results/integration/cross_omics_correlations.csv
```

## Important scientific notes

1. Multi-omics integration is sensitive to batch effects, cell matching, modality-specific sparsity, and sample-level confounding.
2. Single-cell analyses must avoid mixing cells from train/test or case/control groups in inappropriate ways.
3. Spatial transcriptomics spots may contain multiple cells; interpretation differs from single-cell RNA-seq.
4. ChIP-seq and ATAC-seq peaks require genome-build consistency.
5. WES variants must be interpreted with coverage, mapping quality, germline/somatic context, and annotation confidence.
6. Report software versions, genome reference, filtering thresholds, normalization method, integration method, and validation strategy.
7. This repository is a research template and must be adapted to the platform, organism, protocol, and study design.
