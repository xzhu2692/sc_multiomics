#!/usr/bin/env bash
# ============================================================
# FASTQ quality control using FastQC and MultiQC
# ============================================================

set -euo pipefail

CONFIG="${1:-configs/project_config.yaml}"
source Bash/utils_config.sh

SHEET=$(get_yaml_value "$CONFIG" "sample_sheet")
RESULTS_DIR=$(get_yaml_value "$CONFIG" "results_dir")
THREADS=$(get_yaml_value "$CONFIG" "threads")

OUTDIR="${RESULTS_DIR}/01_fastq_qc"
mkdir -p "$OUTDIR"

python - "$SHEET" > "${OUTDIR}/fastq_files.txt" <<'PY'
import sys, pandas as pd
sheet = sys.argv[1]
df = pd.read_csv(sheet)
for _, row in df.iterrows():
    fq_dir = str(row.get("fastq_dir", ""))
    if fq_dir and fq_dir != "nan":
        print(fq_dir)
PY

while read -r FQDIR; do
  if [[ -d "$FQDIR" ]]; then
    find "$FQDIR" -name "*.fastq.gz" >> "${OUTDIR}/all_fastq_files.txt"
  fi
done < "${OUTDIR}/fastq_files.txt"

if [[ -s "${OUTDIR}/all_fastq_files.txt" ]]; then
  fastqc -t "$THREADS" -o "$OUTDIR" $(cat "${OUTDIR}/all_fastq_files.txt")
  multiqc "$OUTDIR" -o "$OUTDIR"
fi

echo "FASTQ QC finished: $OUTDIR"
