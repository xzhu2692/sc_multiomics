#!/usr/bin/env bash
# ============================================================
# Build ChIP-seq consensus peak matrix with bedtools multicov
# ============================================================

set -euo pipefail

CONFIG="${1:-configs/project_config.yaml}"
source Bash/utils_config.sh

RESULTS_DIR=$(get_yaml_value "$CONFIG" "results_dir")
PEAKDIR="${RESULTS_DIR}/06_chipseq/peaks"
BAMDIR="${RESULTS_DIR}/06_chipseq/bam"
OUTDIR="${RESULTS_DIR}/06_chipseq/consensus"
mkdir -p "$OUTDIR"

cat ${PEAKDIR}/*_peaks.narrowPeak \
  | cut -f1-3 \
  | sort -k1,1 -k2,2n \
  | bedtools merge \
  > "${OUTDIR}/consensus_peaks.bed"

bedtools multicov \
  -bams ${BAMDIR}/*.dedup.bam \
  -bed "${OUTDIR}/consensus_peaks.bed" \
  > "${OUTDIR}/consensus_peak_counts.tsv"

echo "Consensus peak matrix created: ${OUTDIR}/consensus_peak_counts.tsv"
