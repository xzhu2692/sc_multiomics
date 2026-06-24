#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Common utility functions for multi-omics pipeline summaries.
"""

from pathlib import Path
import numpy as np
import pandas as pd


def create_dir(path):
    """Create directory if it does not exist."""
    Path(path).mkdir(parents=True, exist_ok=True)


def read_metadata(path):
    """Read metadata CSV."""
    df = pd.read_csv(path)
    if "sample_id" not in df.columns:
        raise ValueError("Metadata must contain sample_id column.")
    return df


def safe_read_table(path, sep=None):
    """Read CSV or TSV by file extension."""
    path = Path(path)
    if sep is None:
        sep = "\t" if path.suffix in [".tsv", ".txt"] else ","
    return pd.read_csv(path, sep=sep)


def benjamini_hochberg(pvalues):
    """Apply Benjamini-Hochberg FDR correction."""
    pvalues = np.asarray(pvalues, dtype=float)
    n = len(pvalues)
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty(n)
    out[order] = q
    return out


def wide_numeric_matrix(df, feature_col):
    """Convert table to numeric matrix with feature IDs."""
    mat = df.drop(columns=[feature_col]).apply(pd.to_numeric, errors="coerce").fillna(0)
    mat.index = df[feature_col].astype(str)
    return mat
