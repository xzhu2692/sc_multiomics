/*
Nextflow template for single-cell multi-omics project.
This minimal template demonstrates how to call the QC collection step.
*/

nextflow.enable.dsl=2

params.sample_sheet = "data/metadata/multiomics_sample_sheet.csv"
params.results_dir = "results"
params.outdir = "results/report"

process COLLECT_QC {
    input:
    path sample_sheet

    output:
    path "pipeline_qc_summary.csv"

    script:
    """
    python Python/01_collect_pipeline_qc.py \
      --metadata ${sample_sheet} \
      --results-dir ${params.results_dir} \
      --output pipeline_qc_summary.csv
    """
}

workflow {
    sample_sheet_ch = Channel.fromPath(params.sample_sheet)
    COLLECT_QC(sample_sheet_ch)
}
