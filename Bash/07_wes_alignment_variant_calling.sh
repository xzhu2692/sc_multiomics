#!/usr/bin/env bash
# ============================================================
# Whole-exome sequencing preprocessing and variant calling template
# ============================================================

set -euo pipefail

CONFIG="${1:-configs/project_config.yaml}"
source Bash/utils_config.sh

SHEET=$(get_yaml_value "$CONFIG" "sample_sheet")
RESULTS_DIR=$(get_yaml_value "$CONFIG" "results_dir")
THREADS=$(get_yaml_value "$CONFIG" "threads")
REF=$(get_yaml_value "$CONFIG" "reference.genome_fasta")
INTERVALS=$(get_yaml_value "$CONFIG" "wes.intervals_bed")

OUTDIR="${RESULTS_DIR}/07_wes"
BAMDIR="${OUTDIR}/bam"
VCFDIR="${OUTDIR}/vcf"
mkdir -p "$BAMDIR" "$VCFDIR"

python - "$SHEET" > "${OUTDIR}/wes_samples.tsv" <<'PY'
import sys, pandas as pd, glob, os
df = pd.read_csv(sys.argv[1])
df = df[df["assay"].astype(str).str.lower().isin(["wes", "exome", "whole_exome"])]
for _, r in df.iterrows():
    fqdir = str(r["fastq_dir"])
    r1 = sorted(glob.glob(os.path.join(fqdir, "*R1*.fastq.gz")))
    r2 = sorted(glob.glob(os.path.join(fqdir, "*R2*.fastq.gz")))
    print(f"{r['sample_id']}\t{','.join(r1)}\t{','.join(r2)}")
PY

while IFS=$'\t' read -r SAMPLE R1 R2; do
  echo "Processing WES sample $SAMPLE"

  bwa mem -t "$THREADS" -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" "$REF" ${R1//,/ } ${R2//,/ } \
    | samtools sort -@ "$THREADS" -o "${BAMDIR}/${SAMPLE}.sorted.bam"

  samtools index "${BAMDIR}/${SAMPLE}.sorted.bam"

  picard MarkDuplicates \
    I="${BAMDIR}/${SAMPLE}.sorted.bam" \
    O="${BAMDIR}/${SAMPLE}.dedup.bam" \
    M="${BAMDIR}/${SAMPLE}.markdup_metrics.txt" \
    CREATE_INDEX=true

  gatk HaplotypeCaller \
    -R "$REF" \
    -I "${BAMDIR}/${SAMPLE}.dedup.bam" \
    -O "${VCFDIR}/${SAMPLE}.g.vcf.gz" \
    -ERC GVCF \
    -L "$INTERVALS" || true

  # Single-sample VCF template.
  gatk HaplotypeCaller \
    -R "$REF" \
    -I "${BAMDIR}/${SAMPLE}.dedup.bam" \
    -O "${VCFDIR}/${SAMPLE}.vcf.gz" \
    -L "$INTERVALS" || true

done < "${OUTDIR}/wes_samples.tsv"

echo "WES processing template finished: $OUTDIR"
