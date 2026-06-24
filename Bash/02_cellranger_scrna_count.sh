#!/usr/bin/env bash
# ============================================================
# Run Cell Ranger count for scRNA-seq samples
# ============================================================

set -euo pipefail

CONFIG="${1:-configs/project_config.yaml}"
source Bash/utils_config.sh

SHEET=$(get_yaml_value "$CONFIG" "sample_sheet")
RESULTS_DIR=$(get_yaml_value "$CONFIG" "results_dir")
CELLRANGER=$(get_yaml_value "$CONFIG" "cellranger.executable")
TRANSCRIPTOME=$(get_yaml_value "$CONFIG" "reference.cellranger_gex_ref")
CORES=$(get_yaml_value "$CONFIG" "cellranger.localcores")
MEM=$(get_yaml_value "$CONFIG" "cellranger.localmem")

OUTDIR="${RESULTS_DIR}/02_cellranger_scrna"
mkdir -p "$OUTDIR"

python - "$SHEET" > "${OUTDIR}/scrna_samples.tsv" <<'PY'
import sys, pandas as pd
df = pd.read_csv(sys.argv[1])
df = df[df["assay"].astype(str).str.lower().isin(["scrna", "single_cell_rna", "scRNA".lower()])]
for _, r in df.iterrows():
    print(f"{r['sample_id']}\t{r['fastq_dir']}")
PY

while IFS=$'\t' read -r SAMPLE FASTQDIR; do
  echo "Running Cell Ranger count for $SAMPLE"
  cd "$OUTDIR"
  "$CELLRANGER" count \
    --id="$SAMPLE" \
    --transcriptome="$TRANSCRIPTOME" \
    --fastqs="$(realpath "$OLDPWD/$FASTQDIR")" \
    --sample="$SAMPLE" \
    --localcores="$CORES" \
    --localmem="$MEM"
  cd - >/dev/null
done < "${OUTDIR}/scrna_samples.tsv"

echo "Cell Ranger scRNA processing finished: $OUTDIR"
