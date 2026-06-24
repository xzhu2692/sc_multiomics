# Workflow overview

## 1. Raw data organization

1. Prepare metadata and sample sheet.
2. Organize FASTQ or BCL files by assay.
3. Prepare reference genome, GTF, indexes, blacklists, and target intervals.
4. Run FastQC and MultiQC.

## 2. Assay-specific preprocessing

### scRNA-seq
- Cell Ranger count
- filtered feature-barcode matrix
- metrics summary

### scATAC-seq / multiome
- Cell Ranger ATAC or Cell Ranger ARC
- fragment file
- peak-barcode matrix
- RNA + ATAC outputs for multiome

### Spatial transcriptomics
- Space Ranger count
- spatial image alignment
- spot-feature matrix

### Bulk RNA-seq
- STAR alignment
- featureCounts gene counts

### ChIP-seq
- Bowtie2/BWA alignment
- duplicate marking
- MACS2 peak calling
- consensus peak matrix

### WES
- BWA alignment
- duplicate marking
- GATK-style variant calling
- variant matrix

## 3. Downstream analysis

- scRNA clustering and cell-type annotation
- scATAC LSI clustering and motif analysis
- spatial clustering and spatial marker analysis
- RNA + ATAC WNN integration
- bulk RNA-seq DESeq2 differential expression
- ChIP-seq differential peak analysis
- WES variant burden and mutation matrix
- cross-omics integration

## 4. Biological interpretation

- cell types and states
- regulatory elements
- transcription factor activity
- spatial tissue niches
- expressed genes affected by variants
- ChIP-seq targets linked to single-cell expression changes
- pathway and gene set enrichment
