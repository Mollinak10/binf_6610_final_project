#!/usr/bin/env python3

"""Run FastQC and fastp on ChIP-seq samples."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path

from validate_samplesheet import validate_samplesheet


def main():
    parser = argparse.ArgumentParser(
        description="Preprocess ChIP-seq reads."
    )
    parser.add_argument("samplesheet", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    sheet = args.samplesheet.resolve()
    outdir = args.outdir.resolve()

    errors = validate_samplesheet(sheet)

    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        return 1

    if args.threads < 1:
        parser.error("--threads must be positive")

    raw_qc = outdir / "fastqc_raw"
    trimmed = outdir / "trimmed"
    fastp_qc = outdir / "fastp"
    trimmed_qc = outdir / "fastqc_trimmed"

    for directory in [raw_qc, trimmed, fastp_qc, trimmed_qc]:
        directory.mkdir(parents=True, exist_ok=True)

    with sheet.open(newline="", encoding="utf-8-sig") as handle:
        samples = list(csv.DictReader(handle))

    for row in samples:
        sample = row["sample_id"].strip()
        fastq = (sheet.parent / row["fastq_1"].strip()).resolve()

        trimmed_fastq = trimmed / f"{sample}.trimmed.fastq.gz"

        print(f"Processing {sample}", flush=True)

        subprocess.run([
            "fastqc",
            "--threads", str(args.threads),
            "--outdir", str(raw_qc),
            str(fastq)
        ], check=True)

        subprocess.run([
            "fastp",
            "--in1", str(fastq),
            "--out1", str(trimmed_fastq),
            "--thread", str(args.threads),
            "--qualified_quality_phred", "20",
            "--cut_tail",
	    "--cut_tail_mean_quality", "20",

	    "--length_required", "30",
            "--json", str(fastp_qc / f"{sample}.json"),
            "--html", str(fastp_qc / f"{sample}.html")
        ], check=True)

        subprocess.run([
            "fastqc",
            "--threads", str(args.threads),
            "--outdir", str(trimmed_qc),
            str(trimmed_fastq)
        ], check=True)

    print(f"Preprocessing completed for {len(samples)} samples.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
