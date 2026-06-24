#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Convert WES VCF files into a sample-by-variant matrix.
"""

import argparse
from pathlib import Path

import pandas as pd
from cyvcf2 import VCF
from tqdm import tqdm


def parse_args():
    parser = argparse.ArgumentParser(description="Convert VCF files to variant matrix.")
    parser.add_argument("--vcf-dir", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-qual", type=float, default=30)
    return parser.parse_args()


def read_vcf(path, min_qual):
    """Read variant IDs from VCF."""
    variants = []
    meta = []
    vcf = VCF(str(path))
    for v in vcf:
        if v.QUAL is not None and v.QUAL < min_qual:
            continue
        vid = f"{v.CHROM}:{v.POS}:{v.REF}>{','.join(v.ALT)}"
        variants.append(vid)
        meta.append({
            "variant_id": vid,
            "chrom": v.CHROM,
            "pos": v.POS,
            "ref": v.REF,
            "alt": ",".join(v.ALT),
            "qual": v.QUAL,
        })
    vcf.close()
    return set(variants), meta


def main():
    args = parse_args()
    vcf_dir = Path(args.vcf_dir)

    sample_variants = {}
    all_meta = []

    for path in tqdm(sorted(vcf_dir.glob("*.vcf.gz")), desc="VCF"):
        sample = path.name.replace(".vcf.gz", "")
        variants, meta = read_vcf(path, args.min_qual)
        sample_variants[sample] = variants
        all_meta.extend(meta)

    all_variants = sorted(set().union(*sample_variants.values())) if sample_variants else []
    rows = []
    for vid in all_variants:
        row = {"variant_id": vid}
        for sample, variants in sample_variants.items():
            row[sample] = int(vid in variants)
        rows.append(row)

    matrix = pd.DataFrame(rows)
    meta = pd.DataFrame(all_meta).drop_duplicates("variant_id") if all_meta else pd.DataFrame()

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    matrix.to_csv(out, index=False)
    meta.to_csv(out.with_name("variant_metadata.csv"), index=False)

    print(f"Variant matrix written to: {out}")


if __name__ == "__main__":
    main()
