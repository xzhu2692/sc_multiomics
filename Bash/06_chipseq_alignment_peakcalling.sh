#!/usr/bin/env bash
# ============================================================
# ChIP-seq / CUT&Tag-like alignment and peak calling template
# ============================================================

set -euo pipefail

CONFIG="${1:-configs/project_config.yaml}"
source Bash/utils_config.sh

SHEET=$(get_yaml_value "$CONFIG" "sample_sheet")
RESULTS_DIR=$(get_yaml_value "$CONFIG" "results_dir")
THREADS=$(get_yaml_value "$CONFIG" "threads")
BT2_INDEX=$(get_yaml_value "$CONFIG" "reference.bowtie2_index")
GENOME_SIZE=$(get_yaml_value "$CONFIG" "chipseq.macs2_genome_size")
QVALUE=$(get_yaml_value "$CONFIG" "chipseq.qvalue")

OUTDIR="${RESULTS_DIR}/06_chipseq"
BAMDIR="${OUTDIR}/bam"
PEAKDIR="${OUTDIR}/peaks"
mkdir -p "$BAMDIR" "$PEAKDIR"

python - "$SHEET" > "${OUTDIR}/chipseq_samples.tsv" <<'PY'
import sys, pandas as pd, glob, os
df = pd.read_csv(sys.argv[1])
df = df[df["assay"].astype(str).str.lower().isin(["chipseq", "chip-seq", "cuttag", "cutandtag"])]
for _, r in df.iterrows():
    fqdir = str(r["fastq_dir"])
    r1 = sorted(glob.glob(os.path.join(fqdir, "*R1*.fastq.gz")))
    r2 = sorted(glob.glob(os.path.join(fqdir, "*R2*.fastq.gz")))
    print(f"{r['sample_id']}\t{','.join(r1)}\t{','.join(r2)}")
PY

while IFS=$'\t' read -r SAMPLE R1 R2; do
  echo "Processing ChIP-seq sample $SAMPLE"

  bowtie2 -x "$BT2_INDEX" -1 ${R1//,/ } -2 ${R2//,/ } -p "$THREADS" \
    | samtools view -b -q 20 \
    | samtools sort -@ "$THREADS" -o "${BAMDIR}/${SAMPLE}.sorted.bam"

  samtools index "${BAMDIR}/${SAMPLE}.sorted.bam"

  picard MarkDuplicates \
    I="${BAMDIR}/${SAMPLE}.sorted.bam" \
    O="${BAMDIR}/${SAMPLE}.dedup.bam" \
    M="${BAMDIR}/${SAMPLE}.markdup_metrics.txt" \
    REMOVE_DUPLICATES=false

  samtools index "${BAMDIR}/${SAMPLE}.dedup.bam"

  macs2 callpeak \
    -t "${BAMDIR}/${SAMPLE}.dedup.bam" \
    -f BAMPE \
    -g "$GENOME_SIZE" \
    -n "$SAMPLE" \
    --outdir "$PEAKDIR" \
    -q "$QVALUE"
done < "${OUTDIR}/chipseq_samples.tsv"

echo "ChIP-seq processing finished: $OUTDIR"
