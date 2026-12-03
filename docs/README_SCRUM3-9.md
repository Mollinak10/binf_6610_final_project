# SCRUM3-9: Align and filter ChIP-seq reads

## Objective

Generate high-quality genomic alignments for downstream
GR binding analysis.

## Subtasks

- SCRUM3-10: Implement Bowtie2 alignment.
- SCRUM3-11: Implement samtools sorting, duplicate marking
  and filtering.

## Software

- Python 3.12.16
- Bowtie2 2.5.5
- SAMtools 1.23.1

## SCRUM3-10: Alignment

Align single-end trimmed FASTQ files using Bowtie2 default
alignment settings.

Usage:

    python bin/align.py samplesheet.csv preprocessing/trimmed reference/index alignment --threads 2

Outputs:

- alignment/sam/sample_id.sam
- alignment/logs/sample_id.bowtie2.log

The index argument specifies the Bowtie2 reference index
prefix. Use the reduced reference for smoke testing and
the GRCh38 no-alt index for full-dataset execution.

## SCRUM3-11: Filtering

Coordinate-sort alignments, mark duplicates and retain
primary, nonduplicate alignments with MAPQ >= 30 on
chromosomes chr1-chr22, chrX and chrY.

Unmapped, secondary, supplementary and QC-failed
alignments are excluded.

Usage:

    python bin/filter_alignments.py samplesheet.csv alignment/sam filtered --threads 2

Outputs:

| Output | Description |
|---|---|
| filtered/bam/sample_id.bam | Filtered BAM |
| filtered/bam/sample_id.bam.bai | BAM index |
| filtered/alignment_stats.tsv | Per-sample alignment statistics |
| filtered/logs/sample_id.markdup.txt | Duplicate marking statistics |
| filtered/logs/sample_id.flagstat.txt | Final alignment statistics |

Intermediate sorted and duplicate-marked BAM files are
removed after successful processing.

## Alignment statistics

- sample_id: Sample identifier
- condition: Treatment condition
- assay: IP or input
- input_reads: Reads entering alignment after preprocessing
- aligned_reads: Primary mapped reads before filtering
- duplicate_reads: Primary mapped reads marked as duplicates
- kept_reads: Reads retained after filtering

## Smoke test results

Testing was performed on Northeastern's Explorer cluster
using the course-provided ChIP-seq smoke dataset.

- Reference index construction: PASS
- Bowtie2 alignment: 12/12 samples
- Alignment rates: 99.86% to 99.98%
- SAMtools processing: 12/12 samples
- Filtered BAM files: 12
- BAM index files: 12
- Alignment statistics: 12 sample records
- Reads with MAPQ below 30: 0 in all final BAMs
- Duplicate-flagged reads: 0 in all final BAMs
- Unmapped reads: 0 in all final BAMs
- Chromosome filtering: PASS
- Coordinate sorting: PASS
- BAM integrity check: PASS
- Alignment and filtering exit codes: 0

## Revalidation following SCRUM3-8 peer review

Following the addition of low-quality 3' read-end
trimming in SCRUM3-8 (commit 5397676), alignment and
filtering were repeated using the updated trimmed reads.

Results:
- Alignment and filtering: 12/12 samples passed
- Alignment rates: 99.86% to 99.98% (unchanged)
- Aligned read counts: unchanged
- Duplicate read counts: unchanged
- Filtered BAM files: 12
- BAM index files: 12
- Invalid reads retained: 0 across all samples
- BAM integrity check: PASS

Changes in retained read counts:

| Sample      | Original | Updated |
|-------------|----------|---------|
| dex15_ip_r2 | 17058    | 17057   |
| dex15_ip_r3 | 12951    | 12950   |

Retained read counts for the remaining 10 samples
were unchanged.

The updated preprocessing resulted in two fewer
retained alignments. All smoke-test acceptance
criteria remain satisfied. No changes to the
alignment or filtering implementation were required.

## Notes and limitations

SAMtools markdup reported a library size estimation
warning because the dataset contains single-end reads.
Duplicate marking completed successfully.

No duplicates were identified in the smoke dataset,
which contains previously filtered reads.

The smoke dataset is intended for technical testing,
not biological interpretation.

Full GRCh38 execution, testing with known duplicate
reads and integrated container testing remain pending.

SAMtools 1.23.1 was installed as a patch release of
the requested 1.23 version.
