#!/usr/bin/env python3
"""SCRUM3-14: compare GR binding at 15 min against 0 min with PyDESeq2.

Inputs
  --counts         counts.tsv: peak_id, chrom, start, end, then one column per IP
                   (column names = the IPs' sample_id), from SCRUM3-13
  --samplesheet    the course samplesheet.csv (used to find the IPs and their condition)
  --library-sizes  library_sizes.tsv: sample_id, library_size (total kept reads per IP)

Outputs (in --outdir)
  de_results.tsv    one row per tested peak: position, baseMean, log2FoldChange,
                    pvalue, padj and status (gained / lost / unchanged / no_padj)
  size_factors.tsv  each IP's library size and scaling factor (used by SCRUM3-17)

Why the library-size trick (request, section 6): DESeq2's default scaling assumes
most peaks do not change. Here nearly every peak gains GR, so the default would
hide the result. PyDESeq2 0.5.4 cannot take our own scaling factors, so we add
each IP's library size as one extra row, name that row as the only "control
gene", and drop the row from the results. The scaling factor of each IP then
becomes its library size divided by the geometric mean of all library sizes.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

LIBSIZE_ROW = "__library_size__"   # name of the extra row; no real peak has this name
POSITION_COLUMNS = ["chrom", "start", "end"]


def fail(message):
    """Stop with a clear message instead of a long Python error."""
    sys.exit(f"ERROR: {message}")


def read_inputs(counts_path, samplesheet_path, libsizes_path):
    sheet = pd.read_csv(samplesheet_path)
    ips = sheet[sheet["assay"] == "ip"].set_index("sample_id")
    if set(ips["condition"]) != {"dex_0min", "dex_15min"}:
        fail(f"expected IPs at dex_0min and dex_15min, found {sorted(set(ips['condition']))}")

    counts = pd.read_csv(counts_path, sep="\t").set_index("peak_id")
    missing = [s for s in ips.index if s not in counts.columns]
    if missing:
        fail(f"counts table has no column for these IPs: {missing}")
    if LIBSIZE_ROW in counts.index:
        fail(f"a peak is named {LIBSIZE_ROW}, which this script reserves")

    lib = pd.read_csv(libsizes_path, sep="\t").set_index("sample_id")["library_size"]
    missing = [s for s in ips.index if s not in lib.index]
    if missing:
        fail(f"library_sizes table has no row for these IPs: {missing}")

    return ips, counts, lib


def main():
    parser = argparse.ArgumentParser(description="Differential GR binding, 15 vs 0 min")
    parser.add_argument("--counts", required=True)
    parser.add_argument("--samplesheet", required=True)
    parser.add_argument("--library-sizes", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--min-reads", type=int, default=10,
                        help="test only peaks with at least this many reads over the six IPs")
    parser.add_argument("--padj", type=float, default=0.05, help="padj cutoff")
    parser.add_argument("--fold", type=float, default=1.5, help="fold-change cutoff")
    args = parser.parse_args()

    ips, counts, lib = read_inputs(args.counts, args.samplesheet, args.library_sizes)
    samples = ips.index.tolist()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # 1. Keep only the peaks with enough reads to test.
    ip_counts = counts[samples].astype(int)
    tested = ip_counts[ip_counts.sum(axis=1) >= args.min_reads]
    print(f"Peaks: {len(ip_counts)} in total, {len(tested)} with >= {args.min_reads} reads (tested)")

    # 2. Add the library sizes as one extra row (the trick).
    libsize_row = pd.DataFrame([lib[samples].astype(int).to_numpy()],
                               index=[LIBSIZE_ROW], columns=samples)
    matrix = pd.concat([tested, libsize_row])

    # 3. Run PyDESeq2. It wants samples as rows and peaks as columns, hence .T
    metadata = ips[["condition"]]
    dds = DeseqDataSet(counts=matrix.T, metadata=metadata, design="~condition",
                       control_genes=[LIBSIZE_ROW], quiet=True)
    dds.deseq2()

    # Check that the trick worked: factor = library size / geometric mean of library sizes.
    sizes = lib[samples].astype(float)
    expected = sizes / math.exp(np.log(sizes).mean())
    got = pd.Series(dds.obs["size_factors"].to_numpy(), index=samples)
    if not np.allclose(got, expected, rtol=1e-6):
        fail("size factors do not match the library sizes; the control_genes trick did not work")

    stats = DeseqStats(dds, contrast=["condition", "dex_15min", "dex_0min"], quiet=True)
    stats.summary()
    res = stats.results_df.drop(index=LIBSIZE_ROW)   # 4. remove the extra row

    # 5. Call gained / lost. An empty (NaN) padj is NEVER significant.
    cut = math.log2(args.fold)
    significant = res["padj"].notna() & (res["padj"] < args.padj)
    res["status"] = "unchanged"
    res.loc[res["padj"].isna(), "status"] = "no_padj"
    res.loc[significant & (res["log2FoldChange"] > cut), "status"] = "gained"
    res.loc[significant & (res["log2FoldChange"] < -cut), "status"] = "lost"

    # 6. Write the results table, with each peak's position.
    positions = [c for c in POSITION_COLUMNS if c in counts.columns]
    out = counts.loc[res.index, positions].join(
        res[["baseMean", "log2FoldChange", "pvalue", "padj", "status"]])
    out.index.name = "peak_id"
    out.to_csv(outdir / "de_results.tsv", sep="\t")

    factors = pd.DataFrame({"sample_id": samples,
                            "condition": ips["condition"].to_numpy(),
                            "library_size": sizes.astype(int).to_numpy(),
                            "size_factor": got.to_numpy()})
    factors.to_csv(outdir / "size_factors.tsv", sep="\t", index=False)

    summary = out["status"].value_counts()
    print("Results:", ", ".join(f"{k} {v}" for k, v in summary.items()))
    print(f"Wrote {outdir / 'de_results.tsv'} and {outdir / 'size_factors.tsv'}")


if __name__ == "__main__":
    main()
