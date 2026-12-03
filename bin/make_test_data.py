#!/usr/bin/env python3
"""Make a small, fake dataset for testing differential_binding.py.

It writes three files, in the same formats the real pipeline will produce:
  samplesheet.csv     12 rows, same columns as the course samplesheet
  counts.tsv          one row per peak, one column per IP (reads in that peak)
  library_sizes.tsv   total kept reads for each IP

The fake data copy the real situation: almost every peak GAINS GR at 15 min,
a few peaks do not change, and a few have too few reads to be tested.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default="test_data", help="folder to write the files into")
    parser.add_argument("--seed", type=int, default=1, help="random seed, so the data are the same every time")
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Samplesheet: 6 IPs + 6 inputs, same columns as the real one
    rows = []
    for condition in ["dex_0min", "dex_15min"]:
        for rep in [1, 2, 3]:
            ip = f"GR_{condition}_rep{rep}"
            inp = f"input_{condition}_rep{rep}"
            rows.append([ip, f"RUN_{ip}", f"fastq/{ip}.fastq.gz", condition, rep, "ip", inp])
            rows.append([inp, f"RUN_{inp}", f"fastq/{inp}.fastq.gz", condition, rep, "input", ""])
    sheet = pd.DataFrame(rows, columns=["sample_id", "run", "fastq_1", "condition",
                                        "replicate", "assay", "control_id"])
    sheet.to_csv(outdir / "samplesheet.csv", index=False)

    ips = sheet[sheet["assay"] == "ip"]
    is_15 = (ips["condition"] == "dex_15min").to_numpy()

    # --- library sizes: about 5 million kept reads each, a little different per IP ---
    lib = pd.DataFrame({"sample_id": ips["sample_id"],
                        "library_size": rng.integers(4_500_000, 5_500_000, size=len(ips))})
    lib.to_csv(outdir / "library_sizes.tsv", sep="\t", index=False)
    scale = (lib["library_size"] / lib["library_size"].mean()).to_numpy()

    # Peaks: 270 that gain, 20 unchanged, 10 almost empty
    n_gain, n_flat, n_low = 270, 20, 10
    base = rng.uniform(20, 200, size=n_gain + n_flat + n_low)
    fold = np.concatenate([rng.uniform(3, 10, n_gain), np.ones(n_flat), np.ones(n_low)])
    base[-n_low:] = 0.5                              # these will have < 10 reads in total

    means = np.outer(base, scale)                   # peaks x IPs
    means[:, is_15] *= fold[:, None]                # 15-min IPs get the gain
    counts = rng.negative_binomial(n=10, p=10 / (10 + means))  # realistic noisy counts

    peak_ids = [f"peak_{i:04d}" for i in range(1, len(base) + 1)]
    table = pd.DataFrame(counts, columns=ips["sample_id"].tolist())
    table.insert(0, "peak_id", peak_ids)
    table.insert(1, "chrom", "chr1")
    table.insert(2, "start", np.arange(len(base)) * 10_000 + 1_000_000)
    table.insert(3, "end", table["start"] + 400)
    table.to_csv(outdir / "counts.tsv", sep="\t", index=False)

    print(f"Wrote test data to {outdir}/ : {len(table)} peaks x {len(ips)} IPs")


if __name__ == "__main__":
    main()
