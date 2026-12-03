#!/usr/bin/env python3
"""Align single-end ChIP-seq reads using Bowtie2."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Align single-end ChIP-seq reads."
    )
    parser.add_argument("samplesheet", type=Path)
    parser.add_argument("trimmed_dir", type=Path)
    parser.add_argument("index", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    if args.threads < 1:
        parser.error("--threads must be positive")

    trimmed_dir = args.trimmed_dir.resolve()
    index = args.index.resolve()
    outdir = args.outdir.resolve()

    sam_dir = outdir / "sam"
    log_dir = outdir / "logs"

    sam_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)

    with args.samplesheet.open(
        newline="", encoding="utf-8-sig"
    ) as handle:
        samples = list(csv.DictReader(handle))

    # Verify all trimmed FASTQ files before alignment.
    for row in samples:
        sample = row["sample_id"].strip()
        fastq = trimmed_dir / f"{sample}.trimmed.fastq.gz"

        if not fastq.is_file():
            print(f"ERROR: Missing FASTQ: {fastq}", file=sys.stderr)
            return 1

    for row in samples:
        sample = row["sample_id"].strip()
        fastq = trimmed_dir / f"{sample}.trimmed.fastq.gz"
        sam_file = sam_dir / f"{sample}.sam"
        log_file = log_dir / f"{sample}.bowtie2.log"

        print(f"Aligning {sample}", flush=True)

        command = [
            "bowtie2",
            "-x", str(index),
            "-U", str(fastq),
            "-p", str(args.threads),
            "-S", str(sam_file),
        ]

        with log_file.open("w") as log:
            subprocess.run(
                command,
                stderr=log,
                check=True,
            )

    print(f"Alignment completed for {len(samples)} samples.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
