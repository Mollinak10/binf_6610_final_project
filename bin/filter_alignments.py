#!/usr/bin/env python3
"""Sort, mark duplicates and filter single-end ChIP-seq alignments."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path


def run(command):
    subprocess.run(command, check=True)


def count_reads(bam, *options):
    return int(subprocess.check_output(
        ["samtools", "view", "-c", *options, str(bam)],
        text=True
    ).strip())


def main():
    parser = argparse.ArgumentParser(
        description="Filter ChIP-seq alignments."
    )
    parser.add_argument("samplesheet", type=Path)
    parser.add_argument("sam_dir", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument(
        "--cleanup-sam",
        action="store_true",
        help="Remove intermediate SAM files after successful filtering"
    )
    args = parser.parse_args()

    if args.threads < 1:
        parser.error("--threads must be positive")

    outdir = args.outdir.resolve()
    bam_dir = outdir / "bam"
    work_dir = outdir / "intermediate"
    log_dir = outdir / "logs"

    for directory in [bam_dir, work_dir, log_dir]:
        directory.mkdir(parents=True, exist_ok=True)

    allowed = {
        f"chr{i}" for i in range(1, 23)
    } | {"chrX", "chrY"}

    with args.samplesheet.open(
        newline="", encoding="utf-8-sig"
    ) as handle:
        samples = list(csv.DictReader(handle))

    statistics = []

    for row in samples:
        sample = row["sample_id"].strip()
        sam = args.sam_dir / f"{sample}.sam"

        if not sam.is_file():
            raise FileNotFoundError(sam)

        sorted_bam = work_dir / f"{sample}.sorted.bam"
        marked_bam = work_dir / f"{sample}.marked.bam"
        final_bam = bam_dir / f"{sample}.bam"

        print(f"Processing {sample}", flush=True)

        # Coordinate sorting.
        run([
            "samtools", "sort",
            "-@", str(args.threads - 1),
            "-o", str(sorted_bam),
            str(sam)
        ])

        # Mark duplicates in single-end alignments.
        run([
            "samtools", "markdup",
            "-s",
            "-f", str(log_dir / f"{sample}.markdup.txt"),
            str(sorted_bam),
            str(marked_bam)
        ])

        run(["samtools", "index", str(marked_bam)])

        # Select allowed chromosomes present in the reference.
        header = subprocess.check_output(
            ["samtools", "view", "-H", str(marked_bam)],
            text=True
        )

        chromosomes = []

        for line in header.splitlines():
            if line.startswith("@SQ\t"):
                for field in line.split("\t"):
                    if field.startswith("SN:"):
                        name = field[3:]
                        if name in allowed:
                            chromosomes.append(name)

        if not chromosomes:
            raise ValueError("No allowed chromosomes found")

        # Exclude unmapped, secondary, supplementary,
        # QC-failed and duplicate reads.
        run([
            "samtools", "view",
            "-b",
            "-q", "30",
            "-F", "3844",
            "-o", str(final_bam),
            str(marked_bam),
            *chromosomes
        ])

        run(["samtools", "index", str(final_bam)])
        run(["samtools", "quickcheck", str(final_bam)])

        total = count_reads(marked_bam, "-F", "2304")
        aligned = count_reads(marked_bam, "-F", "2308")
        duplicates = count_reads(
            marked_bam, "-f", "1024", "-F", "2308"
        )
        kept = count_reads(final_bam)

        statistics.append({
            "sample_id": sample,
            "condition": row["condition"],
            "assay": row["assay"],
            "input_reads": total,
            "aligned_reads": aligned,
            "duplicate_reads": duplicates,
            "kept_reads": kept
        })

        with (log_dir / f"{sample}.flagstat.txt").open("w") as log:
            subprocess.run(
                ["samtools", "flagstat", str(final_bam)],
                stdout=log,
                check=True
            )

        # Remove intermediate BAMs after successful processing.
        sorted_bam.unlink()
        marked_bam.unlink()
        Path(str(marked_bam) + ".bai").unlink()

        # Optionally remove the input SAM to reduce storage usage.
        if args.cleanup_sam:
            sam.unlink()

    fields = [
        "sample_id", "condition", "assay",
        "input_reads", "aligned_reads",
        "duplicate_reads", "kept_reads"
    ]

    with (outdir / "alignment_stats.tsv").open(
        "w", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(statistics)

    print(f"Filtering completed for {len(samples)} samples.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
