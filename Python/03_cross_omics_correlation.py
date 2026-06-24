#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Cross-omics correlation analysis.

Examples:
- gene expression vs ChIP/ATAC peak abundance
- expression vs WES variant burden
- RNA module score vs chromatin accessibility module score
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from utils_multiomics import benjamini_hochberg


def parse_args():
    parser = argparse.ArgumentParser(description="Cross-omics correlation analysis.")
    parser.add_argument("--expression", default=None)
    parser.add_argument("--peaks", default=None)
    parser.add_argument("--variants", default=None)
    parser.add_argument("--output", required=True)
    parser.add_argument("--top-n", type=int, default=500)
    return parser.parse_args()


def read_matrix(path):
    """Read feature-by-sample matrix."""
    df = pd.read_csv(path)
    feature_col = df.columns[0]
    mat = df.drop(columns=[feature_col]).apply(pd.to_numeric, errors="coerce").fillna(0)
    mat.index = df[feature_col].astype(str)
    return mat


def top_variable(mat, n):
    """Keep top variable features."""
    if mat.shape[0] <= n:
        return mat
    var = mat.var(axis=1).sort_values(ascending=False)
    return mat.loc[var.head(n).index]


def pairwise_correlations(mat1, mat2, prefix1, prefix2):
    """Calculate pairwise Spearman correlations for shared samples."""
    shared = [s for s in mat1.columns if s in mat2.columns]
    if len(shared) < 3:
        return pd.DataFrame()

    m1 = mat1[shared]
    m2 = mat2[shared]

    records = []
    for f1 in m1.index:
        x = m1.loc[f1].values
        for f2 in m2.index:
            y = m2.loc[f2].values
            r, p = spearmanr(x, y)
            records.append({
                "omics_1": prefix1,
                "feature_1": f1,
                "omics_2": prefix2,
                "feature_2": f2,
                "spearman_r": r,
                "p_value": p,
            })
    out = pd.DataFrame(records)
    if len(out) > 0:
        out["fdr"] = benjamini_hochberg(out["p_value"].fillna(1).values)
    return out


def main():
    args = parse_args()

    matrices = {}
    if args.expression and Path(args.expression).exists():
        matrices["expression"] = top_variable(read_matrix(args.expression), args.top_n)
    if args.peaks and Path(args.peaks).exists():
        matrices["peaks"] = top_variable(read_matrix(args.peaks), args.top_n)
    if args.variants and Path(args.variants).exists():
        matrices["variants"] = top_variable(read_matrix(args.variants), args.top_n)

    results = []
    keys = list(matrices.keys())

    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            res = pairwise_correlations(matrices[keys[i]], matrices[keys[j]], keys[i], keys[j])
            if len(res) > 0:
                results.append(res)

    out = pd.concat(results, ignore_index=True) if results else pd.DataFrame()
    if len(out) > 0:
        out = out.sort_values("fdr")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    print(f"Cross-omics correlation results written to: {args.output}")


if __name__ == "__main__":
    main()
