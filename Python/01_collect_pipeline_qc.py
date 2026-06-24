#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Collect pipeline-level QC outputs across scRNA, scATAC, spatial, RNA-seq, ChIP-seq, and WES.

This is a flexible summary parser template. It records file existence and selected metrics
when standard output files are available.
"""

import argparse
from pathlib import Path
import json

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(description="Collect multi-omics pipeline QC summary.")
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--results-dir", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def exists(path):
    """Return True if path exists."""
    return Path(path).exists()


def parse_cellranger_metrics(path):
    """Parse Cell Ranger metrics_summary.csv if available."""
    if not Path(path).exists():
        return {}
    try:
        df = pd.read_csv(path)
        if df.shape[0] > 0:
            return df.iloc[0].to_dict()
    except Exception:
        return {}
    return {}


def main():
    args = parse_args()
    meta = pd.read_csv(args.metadata)
    results_dir = Path(args.results_dir)

    records = []

    for _, row in meta.iterrows():
        sample = str(row["sample_id"])
        assay = str(row["assay"]).lower()

        rec = {
            "sample_id": sample,
            "assay": assay,
            "group": row.get("group", ""),
            "batch": row.get("batch", ""),
        }

        if assay in ["scrna", "single_cell_rna"]:
            metrics = results_dir / "02_cellranger_scrna" / sample / "outs" / "metrics_summary.csv"
            rec["cellranger_metrics_exists"] = exists(metrics)
            rec.update({f"cellranger_{k}": v for k, v in parse_cellranger_metrics(metrics).items()})

        if assay in ["spatial", "visium", "spatial_transcriptomics"]:
            metrics = results_dir / "04_spaceranger_spatial" / sample / "outs" / "metrics_summary.csv"
            rec["spaceranger_metrics_exists"] = exists(metrics)
            rec.update({f"spaceranger_{k}": v for k, v in parse_cellranger_metrics(metrics).items()})

        if assay in ["bulk_rnaseq", "rnaseq", "bulk_rna"]:
            bam = results_dir / "05_bulk_rnaseq" / "bam" / f"{sample}.Aligned.sortedByCoord.out.bam"
            rec["bulk_rnaseq_bam_exists"] = exists(bam)

        if assay in ["chipseq", "chip-seq", "cuttag", "cutandtag"]:
            peaks = results_dir / "06_chipseq" / "peaks" / f"{sample}_peaks.narrowPeak"
            rec["chipseq_peak_file_exists"] = exists(peaks)
            if exists(peaks):
                try:
                    rec["n_peaks"] = sum(1 for _ in open(peaks))
                except Exception:
                    rec["n_peaks"] = None

        if assay in ["wes", "exome", "whole_exome"]:
            vcf = results_dir / "07_wes" / "vcf" / f"{sample}.vcf.gz"
            rec["wes_vcf_exists"] = exists(vcf)

        records.append(rec)

    out = pd.DataFrame(records)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    print(f"Pipeline QC summary written to: {args.output}")


if __name__ == "__main__":
    main()
