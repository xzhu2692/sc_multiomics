#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Create final report-ready summary tables for single-cell multi-omics projects.
"""

import argparse
from pathlib import Path

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(description="Create final multi-omics report tables.")
    parser.add_argument("--pipeline-qc", required=True)
    parser.add_argument("--cross-omics", default=None)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    qc = pd.read_csv(args.pipeline_qc)
    qc.to_csv(outdir / "table_pipeline_qc_summary.csv", index=False)

    assay_summary = qc.groupby("assay").size().reset_index(name="n_samples")
    assay_summary.to_csv(outdir / "table_assay_summary.csv", index=False)

    if args.cross_omics and Path(args.cross_omics).exists():
        corr = pd.read_csv(args.cross_omics)
        corr.head(100).to_csv(outdir / "table_top_cross_omics_correlations.csv", index=False)

    print(f"Final report tables written to: {outdir}")


if __name__ == "__main__":
    main()
