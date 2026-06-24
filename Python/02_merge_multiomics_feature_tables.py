#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Merge representative feature tables for multi-omics integration.

This script creates standardized matrix files if common output tables are present.

Expected optional inputs:
- bulk RNA-seq featureCounts: results/05_bulk_rnaseq/gene_counts.txt
- ChIP-seq consensus peaks: results/06_chipseq/consensus/consensus_peak_counts.tsv
- WES variant matrix: results/07_wes/variant_matrix.csv
"""

import argparse
from pathlib import Path

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(description="Merge multi-omics feature tables.")
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--results-dir", default="results")
    return parser.parse_args()


def process_featurecounts(path, output):
    """Process featureCounts output to expression matrix."""
    df = pd.read_csv(path, sep="\t", comment="#")
    if "Geneid" not in df.columns:
        return
    sample_cols = [c for c in df.columns if c.endswith(".bam") or ".bam" in c]
    out = df[["Geneid"] + sample_cols].copy()
    out = out.rename(columns={"Geneid": "feature_id"})
    out.columns = ["feature_id"] + [Path(c).stem.replace(".Aligned.sortedByCoord.out", "") for c in sample_cols]
    out.to_csv(output, index=False)


def process_peak_counts(path, output):
    """Process bedtools multicov peak count table."""
    df = pd.read_csv(path, sep="\t", header=None)
    n_cols = df.shape[1]
    base_cols = ["chrom", "start", "end"]
    sample_cols = [f"sample_{i+1}" for i in range(n_cols - 3)]
    df.columns = base_cols + sample_cols
    df["feature_id"] = df["chrom"].astype(str) + ":" + df["start"].astype(str) + "-" + df["end"].astype(str)
    out = df[["feature_id"] + sample_cols]
    out.to_csv(output, index=False)


def main():
    args = parse_args()
    results_dir = Path(args.results_dir)
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    bulk_counts = results_dir / "05_bulk_rnaseq" / "gene_counts.txt"
    if bulk_counts.exists():
        process_featurecounts(bulk_counts, outdir / "expression_matrix.csv")

    peak_counts = results_dir / "06_chipseq" / "consensus" / "consensus_peak_counts.tsv"
    if peak_counts.exists():
        process_peak_counts(peak_counts, outdir / "peak_matrix.csv")

    wes_variant = results_dir / "07_wes" / "variant_matrix.csv"
    if wes_variant.exists():
        df = pd.read_csv(wes_variant)
        df.to_csv(outdir / "variant_matrix.csv", index=False)

    print(f"Multi-omics feature tables written to: {outdir}")


if __name__ == "__main__":
    main()
