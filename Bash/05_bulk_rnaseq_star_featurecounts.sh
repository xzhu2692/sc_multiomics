#!/usr/bin/env bash
# ============================================================
# Bulk RNA-seq alignment and quantification using STAR and featureCounts
# ============================================================

set -euo pipefail

CONFIG="${1:-configs/project_config.yaml}"
source Bash/utils_config.sh

SHEET=$(get_yaml_value "$CONFIG" "sample_sheet")
RESULTS_DIR=$(get_yaml_value "$CONFIG" "results_dir")
THREADS=$(get_yaml_value "$CONFIG" "threads")
STAR_INDEX=$(get_yaml_value "$CONFIG" "reference.star_index")
GTF=$(get_yaml_value "$CONFIG" "reference.genome_gtf")
STRAND=$(get_yaml_value "$CONFIG" "bulk_rnaseq.strandedness")

OUTDIR="${RESULTS_DIR}/05_bulk_rnaseq"
BAMDIR="${OUTDIR}/bam"
mkdir -p "$OUTDIR" "$BAMDIR"

python - "$SHEET" > "${OUTDIR}/bulk_rnaseq_samples.tsv" <<'PY'
import sys, pandas as pd, glob, os
df = pd.read_csv(sys.argv[1])
df = df[df["assay"].astype(str).str.lower().isin(["bulk_rnaseq", "rnaseq", "bulk_rna"])]
for _, r in df.iterrows():
    fqdir = str(r["fastq_dir"])
    r1 = sorted(glob.glob(os.path.join(fqdir, "*R1*.fastq.gz")))
    r2 = sorted(glob.glob(os.path.join(fqdir, "*R2*.fastq.gz")))
    print(f"{r['sample_id']}\t{','.join(r1)}\t{','.join(r2)}")
PY

while IFS=$'\t' read -r SAMPLE R1 R2; do
  echo "Running STAR for $SAMPLE"
  STAR \
    --genomeDir "$STAR_INDEX" \
    --readFilesIn ${R1//,/ } ${R2//,/ } \
    --readFilesCommand zcat \
    --runThreadN "$THREADS" \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix "${BAMDIR}/${SAMPLE}."

  samtools index "${BAMDIR}/${SAMPLE}.Aligned.sortedByCoord.out.bam"
done < "${OUTDIR}/bulk_rnaseq_samples.tsv"

featureCounts \
  -T "$THREADS" \
  -s "$STRAND" \
  -a "$GTF" \
  -o "${OUTDIR}/gene_counts.txt" \
  ${BAMDIR}/*.bam

echo "Bulk RNA-seq processing finished: $OUTDIR"
