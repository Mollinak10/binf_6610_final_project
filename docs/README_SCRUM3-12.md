# SCRUM3-12: Identify GR binding peaks using matched inputs

## Objective

Identify GR binding peaks for each IP sample using
its matched input control so that binding can be
compared between treatment conditions.

## Software

- MACS3 3.1.0
- Python 3.12

## Implementation

The script reads sample metadata and dynamically
identifies IP samples and their matched controls
using the control_id column.

Before peak calling, it verifies that each control
exists, is an input sample, matches the treatment
condition and replicate, and has an available BAM file.

## Parameters

- Input format: BAM (single-end)
- q-value threshold: 0.01
- --nomodel
- --extsize 200
- --keep-dup all

Additional duplicate filtering is disabled in MACS3
because duplicates have already been removed during
SCRUM3-9.

The effective genome size is configurable using
--genome-size. The default is the MACS3 human-genome
preset (hs). Smoke testing uses 1700000.

## Usage

Full dataset:

    python bin/call_peaks.py \
        samplesheet.csv \
        filtered/bam \
        peaks \
        --genome-size hs

Smoke dataset:

    python bin/call_peaks.py \
        smoke/samplesheet.csv \
        filtered/bam \
        peaks \
        --genome-size 1700000

## Outputs

- <sample_id>_peaks.narrowPeak
- <sample_id>_peaks.xls
- <sample_id>_summits.bed
- peak_counts.tsv
- logs/<sample_id>.macs3.log

Peak filenames follow the naming convention agreed
with the downstream consensus peak analysis.

The peak_counts.tsv file contains sample_id,
condition, replicate, control_id and peak_count.

## Error handling

Empty narrowPeak files are accepted as valid
zero-peak results.

MACS3 execution failures, invalid matched controls
and missing BAM or peak output files cause the
script to fail.

## Smoke-test results

Testing was performed on Northeastern's Explorer
cluster using the course-provided ChIP-seq smoke
dataset and the corrected preprocessing and filtered
BAM outputs following SCRUM3-8 peer review.

| IP sample | Matched input | Peaks |
|---|---|---:|
| dex0_ip_r1 | dex0_input_r1 | 0 |
| dex0_ip_r2 | dex0_input_r2 | 1 |
| dex0_ip_r3 | dex0_input_r3 | 0 |
| dex15_ip_r1 | dex15_input_r1 | 68 |
| dex15_ip_r2 | dex15_input_r2 | 65 |
| dex15_ip_r3 | dex15_input_r3 | 62 |

### Validation summary

- IP samples successfully processed: 6/6
- Matched input controls: 6/6
- narrowPeak files generated: 6
- Peak-count summary records: 6
- Zero-peak samples successfully handled: 2
- Single-peak samples successfully handled: 1
- Total peak calls across six IP samples: 196
- Invalid narrowPeak records: 0
- All peak records contain 10 columns.
- All peak intervals passed coordinate validation.
- All reported peaks satisfy q < 0.01.
- Manual and automated narrowPeak outputs for
  dex15_ip_r1 are byte-for-byte identical.
- Pipeline exit code: 0

## Acceptance criteria

- [x] Call peaks for all six IP samples against
  their respective matched inputs.
- [x] Use MACS3 with q < 0.01, --nomodel and
  --extsize 200.
- [x] Handle samples with few or no peaks without
  crashing.
- [x] Generate peak files and peak-count summaries.

All acceptance criteria were verified using the
smoke dataset.

## Interpretation

The untreated samples produced zero or one peak,
whereas the 15-minute samples produced 62-68 peaks
per replicate. This is consistent with the expected
GR enrichment pattern of the smoke dataset.

The manual and automated tests both produced 68
peaks for dex15_ip_r1, with identical narrowPeak
outputs.

The total of 196 represents peak calls summed
across individual samples, not unique consensus
binding sites.

## Notes and limitations

The smoke dataset contains selected genomic regions
and is intended for functional pipeline testing,
not genome-wide biological interpretation.

The smoke effective genome size of 1700000
approximates the reduced reference length rather
than an independently estimated mappable genome size.

Full GRCh38 dataset validation and integrated
container testing remain pending.
