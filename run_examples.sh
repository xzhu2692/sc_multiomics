#!/usr/bin/env bash
# Example commands for single-cell multi-omics full pipeline.
# Edit paths, sample sheet, and reference databases before running.

bash Bash/01_fastq_qc_multiqc.sh configs/project_config.yaml

bash Bash/02_cellranger_scrna_count.sh configs/project_config.yaml

bash Bash/03_cellranger_arc_multiome.sh configs/project_config.yaml

bash Bash/04_spaceranger_spatial_count.sh configs/project_config.yaml

bash Bash/05_bulk_rnaseq_star_featurecounts.sh configs/project_config.yaml

bash Bash/06_chipseq_alignment_peakcalling.sh configs/project_config.yaml

bash Bash/08_build_consensus_peak_matrix.sh configs/project_config.yaml

bash Bash/07_wes_alignment_variant_calling.sh configs/project_config.yaml

python Python/01_collect_pipeline_qc.py \
  --metadata data/metadata/multiomics_sample_sheet.csv \
  --results-dir results \
  --output results/report/pipeline_qc_summary.csv

python Python/04_vcf_to_variant_matrix.py \
  --vcf-dir results/07_wes/vcf \
  --output results/07_wes/variant_matrix.csv

python Python/02_merge_multiomics_feature_tables.py \
  --metadata data/metadata/multiomics_sample_sheet.csv \
  --results-dir results \
  --output-dir results/integration

python Python/03_cross_omics_correlation.py \
  --expression results/integration/expression_matrix.csv \
  --peaks results/integration/peak_matrix.csv \
  --variants results/integration/variant_matrix.csv \
  --output results/integration/cross_omics_correlations.csv

python Python/05_multiomics_report_tables.py \
  --pipeline-qc results/report/pipeline_qc_summary.csv \
  --cross-omics results/integration/cross_omics_correlations.csv \
  --output-dir results/report
