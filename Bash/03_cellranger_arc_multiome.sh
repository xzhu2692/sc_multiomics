#!/usr/bin/env bash
# ============================================================
# Run Cell Ranger ARC for single-cell multiome RNA + ATAC samples
# ============================================================

set -euo pipefail

CONFIG="${1:-configs/project_config.yaml}"
source Bash/utils_config.sh

SHEET=$(get_yaml_value "$CONFIG" "sample_sheet")
RESULTS_DIR=$(get_yaml_value "$CONFIG" "results_dir")
ARC=$(get_yaml_value "$CONFIG" "cellranger_arc.executable")
REF=$(get_yaml_value "$CONFIG" "reference.cellranger_atac_ref")
CORES=$(get_yaml_value "$CONFIG" "cellranger_arc.localcores")
MEM=$(get_yaml_value "$CONFIG" "cellranger_arc.localmem")

OUTDIR="${RESULTS_DIR}/03_cellranger_arc"
mkdir -p "$OUTDIR"

python - "$SHEET" "$OUTDIR" > "${OUTDIR}/arc_libraries.csv" <<'PY'
import sys, pandas as pd
sheet, outdir = sys.argv[1], sys.argv[2]
df = pd.read_csv(sheet)
df = df[df["assay"].astype(str).str.lower().isin(["multiome", "scrna+scatac", "rna+atac"])]
print("fastqs,sample,library_type")
for _, r in df.iterrows():
    # This template assumes paired RNA and ATAC libraries share sample_id labels.
    # Edit library_type rows according to the actual 10x library naming.
    print(f"{r['fastq_dir']},{r['sample_id']},Gene Expression")
    print(f"{r['fastq_dir']},{r['sample_id']},Chromatin Accessibility")
PY

cd "$OUTDIR"
"$ARC" count \
  --id=multiome_arc_run \
  --reference="$OLDPWD/$REF" \
  --libraries=arc_libraries.csv \
  --localcores="$CORES" \
  --localmem="$MEM" || true
cd - >/dev/null

echo "Cell Ranger ARC template finished: $OUTDIR"
