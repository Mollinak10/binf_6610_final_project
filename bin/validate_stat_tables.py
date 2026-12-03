#!/usr/bin/env python3
"""SCRUM3-17: check the statistical output tables before anyone uses them.

Checks
  1. Each table has exactly the columns listed in schemas/stat_tables.json, in that order.
  2. Peak identifiers are consistent: every peak_id in de_results.tsv is unique
     and exists in counts.tsv (from SCRUM3-13).
  3. The IP tables have one row for each of the six IPs, with no missing values.
  4. status is only gained / lost / unchanged / no_padj, and an empty padj is
     never marked gained or lost.

Exits with an error listing every problem found, so CI fails if a table is wrong.
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

ALLOWED_STATUS = {"gained", "lost", "unchanged", "no_padj"}


def main():
    parser = argparse.ArgumentParser(description="Validate the statistical output tables")
    parser.add_argument("--results-dir", required=True, help="folder with the output tables")
    parser.add_argument("--counts", required=True, help="counts.tsv from SCRUM3-13")
    parser.add_argument("--schema", required=True, help="schemas/stat_tables.json")
    args = parser.parse_args()

    schema = json.loads(Path(args.schema).read_text())
    schema.pop("_note", None)
    problems = []
    tables = {}

    # 1. Columns match the schema.
    for name, expected in schema.items():
        path = Path(args.results_dir) / name
        if not path.exists():
            problems.append(f"{name}: file is missing")
            continue
        table = pd.read_csv(path, sep="\t")
        tables[name] = table
        if list(table.columns) != expected:
            problems.append(f"{name}: columns are {list(table.columns)}, expected {expected}")

    # 2. Peak identifiers are consistent with the count table.
    if "de_results.tsv" in tables:
        de = tables["de_results.tsv"]
        count_ids = set(pd.read_csv(args.counts, sep="\t", usecols=["peak_id"])["peak_id"])
        if de["peak_id"].duplicated().any():
            problems.append("de_results.tsv: some peak_id values appear more than once")
        unknown = set(de["peak_id"]) - count_ids
        if unknown:
            problems.append(f"de_results.tsv: {len(unknown)} peak_id values are not in counts.tsv, "
                            f"e.g. {sorted(unknown)[:3]}")

        # 4. Status values, and empty padj never significant.
        bad = set(de["status"]) - ALLOWED_STATUS
        if bad:
            problems.append(f"de_results.tsv: unexpected status values {sorted(bad)}")
        wrong = de["padj"].isna() & de["status"].isin(["gained", "lost"])
        if wrong.any():
            problems.append(f"de_results.tsv: {int(wrong.sum())} peaks with empty padj are marked gained/lost")

    # 3. IP tables: six IPs, nothing missing.
    for name in ["size_factors.tsv", "ip_scaling_pca.tsv"]:
        if name in tables:
            table = tables[name]
            if len(table) != 6 or table["sample_id"].duplicated().any():
                problems.append(f"{name}: expected 6 different IPs, found {table['sample_id'].nunique()}")
            if table.isna().any().any():
                problems.append(f"{name}: has missing values")

    if problems:
        sys.exit("VALIDATION FAILED:\n  - " + "\n  - ".join(problems))
    print(f"All {len(tables)} statistical tables passed validation.")


if __name__ == "__main__":
    main()
