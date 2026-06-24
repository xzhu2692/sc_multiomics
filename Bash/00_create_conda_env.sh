#!/usr/bin/env bash
# ============================================================
# Create conda environment for single-cell multi-omics pipeline
# ============================================================

set -euo pipefail

conda create -n sc_multiomics_env python=3.10 -y
conda activate sc_multiomics_env

conda install -c conda-forge -c bioconda \
  fastqc multiqc fastp star subread bowtie2 bwa samtools bedtools macs2 picard gatk4 \
  trim-galore cutadapt deeptools qualimap seqkit pandas numpy scipy scikit-learn matplotlib seaborn pyyaml tqdm joblib pysam cyvcf2 \
  -y

echo "Environment sc_multiomics_env is ready."
echo "Cell Ranger, Cell Ranger ARC, and Space Ranger may need separate installation from 10x Genomics."
