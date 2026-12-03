#!/usr/bin/env python3
"""Call GR binding peaks using MACS3 and matched input controls."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Call ChIP-seq peaks using matched inputs."
    )
    parser.add_argument("samplesheet", type=Path)
    parser.add_argument("bam_dir", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument(
        "--genome-size",
        default="hs",
        help="MACS3 effective genome size (default: hs)"
    )
    args = parser.parse_args()

    bam_dir = args.bam_dir.resolve()
    outdir = args.outdir.resolve()
    log_dir = outdir / "logs"

    outdir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)

    with args.samplesheet.open(
        newline="", encoding="utf-8-sig"
    ) as handle:
        samples = list(csv.DictReader(handle))

    sample_map = {
        row["sample_id"]: row for row in samples
    }

    ip_samples = [
        row for row in samples if row["assay"] == "ip"
    ]

    if not ip_samples:
        raise ValueError("No IP samples found")

    # Validate all treatment-control pairs before execution.
    for row in ip_samples:
        sample = row["sample_id"]
        control = row["control_id"]

        if control not in sample_map:
            raise ValueError(
                f"{sample}: missing matched control {control}"
            )

        matched = sample_map[control]

        if matched["assay"] != "input":
            raise ValueError(
                f"{sample}: control must be an input sample"
            )

        if (
            matched["condition"] != row["condition"]
            or matched["replicate"] != row["replicate"]
        ):
            raise ValueError(
                f"{sample}: mismatched input control"
            )

        for sample_id in [sample, control]:
            bam = bam_dir / f"{sample_id}.bam"
            if not bam.is_file():
                raise FileNotFoundError(bam)

    statistics = []

    for row in ip_samples:
        sample = row["sample_id"]
        control = row["control_id"]

        treatment_bam = bam_dir / f"{sample}.bam"
        control_bam = bam_dir / f"{control}.bam"

        print(
            f"Calling peaks: {sample} vs {control}",
            flush=True
        )

        peak_file = outdir / f"{sample}_peaks.narrowPeak"

        # Prevent stale peak files from masking failures.
        peak_file.unlink(missing_ok=True)

        command = [
            "macs3", "callpeak",
            "-t", str(treatment_bam),
            "-c", str(control_bam),
            "-f", "BAM",
            "-g", args.genome_size,
            "-n", sample,
            "--outdir", str(outdir),
            "-q", "0.01",
            "--nomodel",
            "--extsize", "200",
            "--keep-dup", "all"
        ]

        with (log_dir / f"{sample}.macs3.log").open("w") as log:
            subprocess.run(
                command,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True
            )

        if not peak_file.is_file():
            raise FileNotFoundError(
                f"MACS3 did not generate {peak_file}"
            )

        # An empty peak file is a valid zero-peak result.
        with peak_file.open() as handle:
            peak_count = sum(
                1 for line in handle
                if line.strip()
                and not line.startswith(
                    ("#", "track ", "browser ")
                )
            )

        statistics.append({
            "sample_id": sample,
            "condition": row["condition"],
            "replicate": row["replicate"],
            "control_id": control,
            "peak_count": peak_count
        })

        print(f"{sample}: {peak_count} peaks", flush=True)

    fields = [
        "sample_id",
        "condition",
        "replicate",
        "control_id",
        "peak_count"
    ]

    with (outdir / "peak_counts.tsv").open(
        "w", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(statistics)

    print(
        f"Peak calling completed for {len(ip_samples)} IP samples."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
