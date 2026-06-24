# Example input files

## multiomics_sample_sheet.csv

```csv
sample_id,subject_id,assay,platform,fastq_dir,group,batch,reference
S001,P001,scRNA,10x,data/raw_fastq/S001,Control,Batch1,data/reference/refdata-gex-GRCh38
S002,P001,scATAC,10x,data/raw_fastq/S002,Control,Batch1,data/reference/refdata-atac-GRCh38
S003,P001,spatial,10x_visium,data/raw_fastq/S003,Control,Batch1,data/reference/refdata-gex-GRCh38
S004,P001,bulk_RNAseq,illumina,data/raw_fastq/S004,Control,Batch1,data/reference/genome.fa
S005,P001,ChIPseq,illumina,data/raw_fastq/S005,Control,Batch1,data/reference/genome.fa
S006,P001,WES,illumina,data/raw_fastq/S006,Control,Batch1,data/reference/genome.fa
```

## cell type marker file

```csv
cell_type,gene
T cell,CD3D
T cell,CD3E
B cell,MS4A1
Macrophage,LYZ
Epithelial,EPCAM
```

## design matrix

```csv
sample_id,group,batch,subject_id
S001,Control,Batch1,P001
S002,Case,Batch1,P002
```
