#!/usr/bin/env python3
"""SCRUM3-17: PCA of the six IPs, joined with each IP's scaling factor.

Answers "Do the replicates agree?" (request, section 5). If they agree, the three
0-min IPs sit close together, the three 15-min IPs sit close together, and PC1
separates the two groups.

Inputs
  --counts        counts.tsv from SCRUM3-13 (peak_id, chrom, start, end, one column per IP)
  --size-factors  size_factors.tsv from SCRUM3-14 (sample_id, condition, library_size, size_factor)

Outputs (in --outdir)
  ip_scaling_pca.tsv  one row per IP: sample_id, condition, library_size, size_factor, PC1, PC2
  pca_variance.tsv    how much of the variation PC1 and PC2 explain (for the plot's axis labels)

Method: divide each IP's counts by its scaling factor, take log2(count + 1), keep
the 500 peaks that vary most between IPs (as DESeq2's plotPCA does), centre each
peak, and run PCA with numpy.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def fail(message):
    sys.exit(f"ERROR: {message}")


def main():
    parser = argparse.ArgumentParser(description="PCA of the six IPs")
    parser.add_argument("--counts", required=True)
    parser.add_argument("--size-factors", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--min-reads", type=int, default=10,
                        help="use only peaks with at least this many reads (same as SCRUM3-14)")
    parser.add_argument("--top", type=int, default=500, help="number of most variable peaks to use")
    args = parser.parse_args()

    factors = pd.read_csv(args.size_factors, sep="\t")
    samples = factors["sample_id"].tolist()
    counts = pd.read_csv(args.counts, sep="\t").set_index("peak_id")
    missing = [s for s in samples if s not in counts.columns]
    if missing:
        fail(f"counts table has no column for these IPs: {missing}")

    # 1. Same peaks as the test: at least --min-reads reads over the six IPs.
    ip_counts = counts[samples].astype(float)
    ip_counts = ip_counts[ip_counts.sum(axis=1) >= args.min_reads]

    # 2. Scale each IP by its factor, then log2(x + 1) so a few huge peaks don't dominate.
    scaled = ip_counts / factors.set_index("sample_id")["size_factor"][samples]
    logged = np.log2(scaled + 1)

    # 3. Keep the most variable peaks.
    top = logged.loc[logged.var(axis=1).sort_values(ascending=False).index[: args.top]]
    print(f"PCA on {len(top)} most variable peaks (of {len(logged)} with >= {args.min_reads} reads)")

    # 4. PCA: centre each peak, then singular value decomposition. Rows = IPs.
    x = (top.T - top.T.mean(axis=0)).to_numpy()
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    pcs = u * s
    variance = s**2 / (s**2).sum()

    out = factors.copy()
    out["PC1"] = pcs[:, 0]
    out["PC2"] = pcs[:, 1]

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out.to_csv(outdir / "ip_scaling_pca.tsv", sep="\t", index=False)
    pd.DataFrame({"component": ["PC1", "PC2"],
                  "percent_variance": np.round(100 * variance[:2], 1)}
                 ).to_csv(outdir / "pca_variance.tsv", sep="\t", index=False)

    print(f"PC1 explains {100 * variance[0]:.1f}%, PC2 {100 * variance[1]:.1f}%")
    print(out[["sample_id", "condition", "PC1", "PC2"]].round(2).to_string(index=False))
    print(f"Wrote {outdir / 'ip_scaling_pca.tsv'} and {outdir / 'pca_variance.tsv'}")


if __name__ == "__main__":
    main()
