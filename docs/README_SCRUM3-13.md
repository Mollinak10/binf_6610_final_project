# SCRUM3-13: Consensus peaks and count matrix

## Files
- `bin/consensus_counts.py`: the step (request steps 7 and 8)
- `bin/make_test_bams.py`: makes small fake BAMs and peak files for testing (needs samtools)

## What it does
1. Pools the MACS3 peaks of the six IPs, merges peaks that overlap or touch, and keeps
   the regions called in at least 2 of the 6 IPs (the consensus peaks).
2. Counts the reads in each consensus peak for each IP with featureCounts.
3. Takes each IP's library size (its kept reads) from featureCounts' summary.

## What it needs from AP (SCRUM3-9, SCRUM3-12)
- One filtered BAM per IP: `<bam-dir>/<sample_id>.bam`
- One MACS3 peak file per IP: `<peaks-dir>/<sample_id>_peaks.narrowPeak`
- `sample_id` as in the samplesheet. Duplicates should be removed; if they are only
  marked, `--ignoreDup` leaves them out of both the counts and the library size.

## Run it
```bash
python3 bin/make_test_bams.py --outdir test_bams
python3 bin/consensus_counts.py \
  --samplesheet test_bams/samplesheet.csv \
  --peaks-dir test_bams/peaks --bam-dir test_bams/bams --outdir cc_out
```
On the fake data: 40 regions, 37 called in >= 2 IPs; the same 37 as `bedtools merge`.
Library sizes equal `samtools view -c`.

## Outputs
- `consensus_peaks.bed`: chrom, start, end, peak_id, n_ips (for SCRUM3-18 and SCRUM3-19)
- `counts.tsv`: peak_id, chrom, start, end, one count column per IP (for SCRUM3-14, SCRUM3-17)
- `library_sizes.tsv`: sample_id, library_size (for SCRUM3-14)
- `featurecounts/`: featureCounts' own output

Coordinates are BED style (start from 0, end not included).

## The whole statistics chain
```bash
python3 bin/consensus_counts.py   --samplesheet S --peaks-dir P --bam-dir B --outdir out
python3 bin/differential_binding.py --counts out/counts.tsv --samplesheet S \
        --library-sizes out/library_sizes.tsv --outdir out
python3 bin/pca_ips.py            --counts out/counts.tsv --size-factors out/size_factors.tsv --outdir out
python3 bin/validate_stat_tables.py --results-dir out --counts out/counts.tsv --schema schemas/stat_tables.json
```
