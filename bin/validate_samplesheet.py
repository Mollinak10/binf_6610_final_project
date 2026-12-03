#!/usr/bin/env python3

"""Validate ChIP-seq samplesheet and input FASTQ files."""

import argparse
import csv
import sys
from pathlib import Path


REQUIRED_COLUMNS = {
    "sample_id",
    "run",
    "fastq_1",
    "condition",
    "replicate",
    "assay",
    "control_id",
}

CONDITIONS = {"dex_0min", "dex_15min"}
ASSAYS = {"ip", "input"}


def validate_samplesheet(samplesheet):
    samplesheet = Path(samplesheet).resolve()
    errors = []
    samples = {}

    if not samplesheet.is_file():
        return [f"Samplesheet not found: {samplesheet}"]

    with samplesheet.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)

        missing = REQUIRED_COLUMNS - set(reader.fieldnames or [])

        if missing:
            return [
                f"Missing required columns: {', '.join(sorted(missing))}"
            ]

        for line, row in enumerate(reader, start=2):

            if None in row or any(row[c] is None for c in REQUIRED_COLUMNS):
                errors.append(f"Line {line}: malformed CSV row")
                continue

            row = {key: value.strip() for key, value in row.items()}
            sample_id = row["sample_id"]

            if not sample_id:
                errors.append(f"Line {line}: empty sample_id")
                continue

            if sample_id in samples:
                errors.append(f"Duplicate sample_id: {sample_id}")
                continue

            samples[sample_id] = row

            if not row["run"]:
                errors.append(f"{sample_id}: missing run accession")

            if row["condition"] not in CONDITIONS:
                errors.append(f"{sample_id}: invalid condition")

            if row["assay"] not in ASSAYS:
                errors.append(f"{sample_id}: invalid assay")

            try:
                if int(row["replicate"]) < 1:
                    raise ValueError
            except ValueError:
                errors.append(f"{sample_id}: invalid replicate")

            fastq = samplesheet.parent / row["fastq_1"]

            if not row["fastq_1"] or not fastq.is_file():
                errors.append(f"{sample_id}: FASTQ not found: {fastq}")
            else:
                try:
                    with fastq.open("rb") as handle:
                        handle.read(1)
                except OSError:
                    errors.append(f"{sample_id}: FASTQ is not readable")

    for sample_id, row in samples.items():

        if row["assay"] == "ip":
            control = samples.get(row["control_id"])

            if control is None:
                errors.append(f"{sample_id}: missing input control")
                continue

            if control["assay"] != "input":
                errors.append(f"{sample_id}: control must be an input")

            if control["condition"] != row["condition"]:
                errors.append(f"{sample_id}: control condition mismatch")

            if control["replicate"] != row["replicate"]:
                errors.append(f"{sample_id}: control replicate mismatch")

        elif row["assay"] == "input" and row["control_id"]:
            errors.append(f"{sample_id}: input must not specify a control")

    ip_conditions = {
        row["condition"]
        for row in samples.values()
        if row["assay"] == "ip"
    }

    for condition in sorted(CONDITIONS - ip_conditions):
        errors.append(f"No IP samples for condition: {condition}")

    return errors


def main():
    parser = argparse.ArgumentParser(
        description="Validate a ChIP-seq samplesheet."
    )
    parser.add_argument("samplesheet", type=Path)
    args = parser.parse_args()

    try:
        errors = validate_samplesheet(args.samplesheet)
    except (OSError, csv.Error, UnicodeError) as exc:
        errors = [str(exc)]

    if errors:
        print("Samplesheet validation FAILED", file=sys.stderr)

        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)

        return 1

    print("Samplesheet validation PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
