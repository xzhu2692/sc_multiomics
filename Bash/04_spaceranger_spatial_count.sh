#!/usr/bin/env bash
# ============================================================
# Run Space Ranger count for 10x Visium spatial transcriptomics
# ============================================================

set -euo pipefail

CONFIG="${1:-configs/project_config.yaml}"
source Bash/utils_config.sh

SHEET=$(get_yaml_value "$CONFIG" "sample_sheet")
RESULTS_DIR=$(get_yaml_value "$CONFIG" "results_dir")
SPACERANGER=$(get_yaml_value "$CONFIG" "spaceranger.executable")
TRANSCRIPTOME=$(get_yaml_value "$CONFIG" "reference.spaceranger_ref")
CORES=$(get_yaml_value "$CONFIG" "spaceranger.localcores")
MEM=$(get_yaml_value "$CONFIG" "spaceranger.localmem")

OUTDIR="${RESULTS_DIR}/04_spaceranger_spatial"
mkdir -p "$OUTDIR"

python - "$SHEET" > "${OUTDIR}/spatial_samples.tsv" <<'PY'
import sys, pandas as pd
df = pd.read_csv(sys.argv[1])
df = df[df["assay"].astype(str).str.lower().isin(["spatial", "visium", "spatial_transcriptomics"])]
for _, r in df.iterrows():
    image = r.get("histology_image", "")
    slide = r.get("slide", "")
    area = r.get("area", "")
    print(f"{r['sample_id']}\t{r['fastq_dir']}\t{image}\t{slide}\t{area}")
PY

while IFS=$'\t' read -r SAMPLE FASTQDIR IMAGE SLIDE AREA; do
  echo "Running Space Ranger for $SAMPLE"
  cd "$OUTDIR"

  # Add --image, --slide, and --area when Visium image metadata are available.
  "$SPACERANGER" count \
    --id="$SAMPLE" \
    --transcriptome="$OLDPWD/$TRANSCRIPTOME" \
    --fastqs="$OLDPWD/$FASTQDIR" \
    --sample="$SAMPLE" \
    --localcores="$CORES" \
    --localmem="$MEM" || true

  cd - >/dev/null
done < "${OUTDIR}/spatial_samples.tsv"

echo "Space Ranger template finished: $OUTDIR"
