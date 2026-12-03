#!/usr/bin/env python3
"""Make small fake BAMs and MACS3-style peak files to test consensus_counts.py.

Writes, in --outdir:
  samplesheet.csv                         12 rows, same columns as the course samplesheet
  bams/<sample_id>.bam (+ .bai)           one sorted BAM per IP, 51-bp single-end reads
  peaks/<sample_id>_peaks.narrowPeak      one peak file per IP
  expected.tsv                            the right answer: which regions should be kept

Each fake region is "called" by a random number of IPs (1 to 6), with slightly
different edges in each IP, like real MACS3 output. Regions called by only one IP
must be dropped. Needs samtools.
"""
import argparse
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

READ_LEN = 51
CHROM, CHROM_LEN = "chr1", 200_000


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default="test_bams")
    parser.add_argument("--regions", type=int, default=40)
    parser.add_argument("--seed", type=int, default=2)
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    out = Path(args.outdir)
    (out / "bams").mkdir(parents=True, exist_ok=True)
    (out / "peaks").mkdir(parents=True, exist_ok=True)

    # Samplesheet, same layout as the real one.
    rows = []
    for condition in ["dex_0min", "dex_15min"]:
        for rep in [1, 2, 3]:
            ip, inp = f"GR_{condition}_rep{rep}", f"input_{condition}_rep{rep}"
            rows.append([ip, f"RUN_{ip}", f"fastq/{ip}.fastq.gz", condition, rep, "ip", inp])
            rows.append([inp, f"RUN_{inp}", f"fastq/{inp}.fastq.gz", condition, rep, "input", ""])
    sheet = pd.DataFrame(rows, columns=["sample_id", "run", "fastq_1", "condition",
                                        "replicate", "assay", "control_id"])
    sheet.to_csv(out / "samplesheet.csv", index=False)
    ips = sheet[sheet["assay"] == "ip"]

    # Regions 4 kb apart, 300 bp wide, each called by 1-6 IPs.
    centres = 5_000 + 4_000 * np.arange(args.regions)
    callers = [rng.choice(ips["sample_id"], size=rng.integers(1, 7), replace=False)
               for _ in centres]
    pd.DataFrame({"chrom": CHROM, "centre": centres, "n_ips": [len(c) for c in callers]}
                 ).to_csv(out / "expected.tsv", sep="\t", index=False)

    for sample, condition in zip(ips["sample_id"], ips["condition"]):
        # Peak file: this IP's peaks, edges moved by up to 40 bp.
        lines = []
        for i, (c, who) in enumerate(zip(centres, callers)):
            if sample in who:
                s, e = c - 150 + rng.integers(-40, 41), c + 150 + rng.integers(-40, 41)
                lines.append(f"{CHROM}\t{s}\t{e}\t{sample}_peak_{i}\t100\t.\t5\t10\t8\t150")
        (out / "peaks" / f"{sample}_peaks.narrowPeak").write_text("\n".join(lines) + "\n")

        # Reads: some in every region (more at 15 min), plus background everywhere.
        per_region = 40 if condition == "dex_15min" else 8
        starts = [rng.integers(c - 150, c + 150 - READ_LEN, size=rng.poisson(per_region))
                  for c in centres]
        starts.append(rng.integers(0, CHROM_LEN - READ_LEN, size=2_000))
        starts = np.sort(np.concatenate(starts))

        sam = [f"@HD\tVN:1.6\tSO:coordinate", f"@SQ\tSN:{CHROM}\tLN:{CHROM_LEN}"]
        for n, s in enumerate(starts):
            sam.append(f"r{n}\t0\t{CHROM}\t{s + 1}\t60\t{READ_LEN}M\t*\t0\t0\t{'A' * READ_LEN}\t{'I' * READ_LEN}")
        bam = out / "bams" / f"{sample}.bam"
        subprocess.run(["samtools", "view", "-b", "-o", str(bam), "-"],
                       input="\n".join(sam) + "\n", text=True, check=True)
        subprocess.run(["samtools", "index", str(bam)], check=True)

    kept = sum(len(c) >= 2 for c in callers)
    print(f"Wrote test data to {out}/: {args.regions} regions, {kept} called in >= 2 IPs")


if __name__ == "__main__":
    main()
