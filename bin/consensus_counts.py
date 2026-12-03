#!/usr/bin/env python3
"""SCRUM3-13: consensus peaks and the count matrix.

Step 7 of the request: keep the peaks that are called in at least 2 of the 6 IPs.
Step 8: count the reads in each consensus peak for each IP with featureCounts.

Inputs
  --samplesheet  the course samplesheet.csv (the IP rows say which samples to use)
  --peaks-dir    one MACS3 peak file per IP, named <sample_id>_peaks.narrowPeak (from SCRUM3-12)
  --bam-dir      one filtered BAM per IP, named <sample_id>.bam (from SCRUM3-9)

Outputs (in --outdir)
  consensus_peaks.bed  chrom, start, end, peak_id, n_ips (how many IPs called it)
                       -> used by SCRUM3-18 (nearest gene) and SCRUM3-19 (signal profile)
  counts.tsv           peak_id, chrom, start, end, then one column of read counts per IP
                       -> used by SCRUM3-14 and SCRUM3-17
  library_sizes.tsv    sample_id, library_size (reads in each filtered BAM)
                       -> used by SCRUM3-14 for the library-size scaling
  featurecounts/       featureCounts' own output, kept for checking

Coordinates are BED style: start counts from 0, end is not included.
How peaks are merged: all IPs' peaks are pooled and sorted; peaks that overlap or
touch are merged into one region (as `bedtools merge` does). A region is kept if
peaks from at least --min-ips different IPs fall in it.
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

# featureCounts summary rows that are NOT kept reads, so they are left out of the library size.
NOT_KEPT = {"Unassigned_Unmapped", "Unassigned_Duplicate", "Unassigned_Secondary",
            "Unassigned_MappingQuality", "Unassigned_Chimera"}


def fail(message):
    sys.exit(f"ERROR: {message}")


def find_inputs(samplesheet, peaks_dir, bam_dir):
    """Return the IP sample IDs and the paths of their peak files and BAMs."""
    sheet = pd.read_csv(samplesheet)
    ips = sheet.loc[sheet["assay"] == "ip", "sample_id"].tolist()
    if not ips:
        fail("the samplesheet has no IP rows")
    peaks = {s: Path(peaks_dir) / f"{s}_peaks.narrowPeak" for s in ips}
    bams = {s: Path(bam_dir) / f"{s}.bam" for s in ips}
    missing = [str(p) for p in list(peaks.values()) + list(bams.values()) if not p.exists()]
    if missing:
        fail("these input files do not exist:\n  " + "\n  ".join(missing))
    return ips, peaks, bams


def consensus_peaks(peak_files, min_ips):
    """Merge overlapping peaks from all IPs; keep regions called in >= min_ips IPs."""
    frames = []
    for sample, path in peak_files.items():
        p = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2],
                        names=["chrom", "start", "end"])
        p["sample"] = sample
        frames.append(p)
    allpeaks = pd.concat(frames).sort_values(["chrom", "start", "end"])

    regions = []          # each: [chrom, start, end, set of samples]
    for chrom, start, end, sample in allpeaks.itertuples(index=False):
        last = regions[-1] if regions else None
        if last and last[0] == chrom and start <= last[2]:   # overlaps or touches the last region
            last[2] = max(last[2], end)
            last[3].add(sample)
        else:
            regions.append([chrom, start, end, {sample}])

    kept = [r for r in regions if len(r[3]) >= min_ips]
    table = pd.DataFrame({"chrom": [r[0] for r in kept],
                          "start": [r[1] for r in kept],
                          "end": [r[2] for r in kept],
                          "n_ips": [len(r[3]) for r in kept]})
    table.insert(3, "peak_id", [f"peak_{i:05d}" for i in range(1, len(table) + 1)])
    print(f"Peaks: {len(allpeaks)} called over {len(peak_files)} IPs -> {len(regions)} merged regions "
          f"-> {len(table)} called in >= {min_ips} IPs (consensus)")
    return table


def run_featurecounts(peaks, bams, outdir, threads):
    """Count reads per consensus peak per BAM. Returns featureCounts' output path."""
    fc_dir = outdir / "featurecounts"
    fc_dir.mkdir(exist_ok=True)
    saf = fc_dir / "consensus_peaks.saf"
    # SAF format counts from 1 and includes the end, so BED start + 1.
    pd.DataFrame({"GeneID": peaks["peak_id"], "Chr": peaks["chrom"],
                  "Start": peaks["start"] + 1, "End": peaks["end"], "Strand": "+"}
                 ).to_csv(saf, sep="\t", index=False)
    out = fc_dir / "counts.txt"
    command = ["featureCounts", "-F", "SAF", "-a", str(saf), "-o", str(out),
               "-T", str(threads), "--ignoreDup"] + [str(b) for b in bams.values()]
    print("Running:", " ".join(command))
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        fail(f"featureCounts failed:\n{result.stderr}")
    return out


def main():
    parser = argparse.ArgumentParser(description="Consensus peaks and count matrix")
    parser.add_argument("--samplesheet", required=True)
    parser.add_argument("--peaks-dir", required=True)
    parser.add_argument("--bam-dir", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--min-ips", type=int, default=2, help="keep peaks called in at least this many IPs")
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ips, peak_files, bams = find_inputs(args.samplesheet, args.peaks_dir, args.bam_dir)

    # 1. Consensus peaks.
    peaks = consensus_peaks(peak_files, args.min_ips)
    if peaks.empty:
        fail("no peak is called in enough IPs; check the MACS3 output")
    peaks[["chrom", "start", "end", "peak_id", "n_ips"]].to_csv(
        outdir / "consensus_peaks.bed", sep="\t", index=False, header=False)

    # 2. Count reads with featureCounts.
    fc_out = run_featurecounts(peaks, bams, outdir, args.threads)
    path_to_sample = {str(b): s for s, b in bams.items()}

    # 3. Count matrix: rename the BAM-path columns to sample IDs, add positions.
    fc = pd.read_csv(fc_out, sep="\t", comment="#").set_index("Geneid")
    fc = fc.rename(columns=path_to_sample)[ips]
    counts = peaks.set_index("peak_id")[["chrom", "start", "end"]].join(fc)
    counts.index.name = "peak_id"
    counts.to_csv(outdir / "counts.tsv", sep="\t")

    # 4. Library sizes: every read featureCounts saw in the BAM, minus reads that are not kept.
    summary = pd.read_csv(f"{fc_out}.summary", sep="\t").set_index("Status")
    summary = summary.rename(columns=path_to_sample)[ips]
    library = summary.drop(index=[r for r in NOT_KEPT if r in summary.index]).sum()
    pd.DataFrame({"sample_id": ips, "library_size": library[ips].astype(int).to_numpy()}
                 ).to_csv(outdir / "library_sizes.tsv", sep="\t", index=False)

    in_peaks = counts[ips].sum() / library[ips]
    print("Fraction of reads in consensus peaks per IP:",
          ", ".join(f"{s} {f:.1%}" for s, f in in_peaks.items()))
    print(f"Wrote consensus_peaks.bed, counts.tsv and library_sizes.tsv to {outdir}/")


if __name__ == "__main__":
    main()
