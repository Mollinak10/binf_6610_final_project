# SCRUM3-8: Validate and preprocess ChIP-seq reads

## Objective

Validate sample metadata and preprocess single-end ChIP-seq
reads for downstream GR binding analysis.

## Software

- Python 3.12.16
- FastQC 0.13.0
- fastp 1.4.0

## Samplesheet validation

The validator checks required columns, unique sample IDs,
input file accessibility, treatment conditions, assay types,
replicate values and matched input controls.

Relative FASTQ paths are resolved from the samplesheet directory.

## Usage

Validate the samplesheet:

    python bin/validate_samplesheet.py /path/to/samplesheet.csv

Run automated validation tests:

    python -m unittest discover -s tests -v

Run preprocessing:

    python bin/preprocess.py /path/to/samplesheet.csv preprocessing --threads 2

## Preprocessing

FastQC is performed before and after fastp preprocessing.
fastp performs adapter trimming, low-quality read-end trimming and read-level quality filtering.

Current parameters:
- Qualified base quality: Q20
- Minimum read length: 30 bp
- Threads: 2 (configurable)
- Other fastp parameters: defaults
- Trim low-quality 3' read ends: --cut_tail
- Tail-trimming mean quality threshold: Q20 (--cut_tail_mean_quality 20)

## Outputs

| Directory | Contents |
|---|---|
| fastqc_raw/ | Raw FASTQ quality reports |
| trimmed/ | sample_id.trimmed.fastq.gz |
| fastp/ | Per-sample JSON and HTML reports |
| fastqc_trimmed/ | Post-trimming quality reports |

## Smoke test results

Testing was performed on Northeastern's Explorer cluster
using the course-provided ChIP-seq smoke dataset.

- Samplesheet validation: PASS
- Automated validation tests: 13/13 passed
- Samples processed: 12/12
- Trimmed FASTQ files: 12
- Raw FastQC reports: 24 files
- Post-trimming FastQC reports: 24 files
- fastp reports: 24 files
- Preprocessing exit code: 0
- Gzip integrity check: PASS
- Per-sample read retention: 99.17% to 100%

All five SCRUM3-8 acceptance criteria were demonstrated
on the smoke dataset.

The smoke dataset is intended for technical pipeline testing,
not biological interpretation.

### Quality trimming verification

Following peer review, low-quality 3' end trimming was
enabled using --cut_tail and --cut_tail_mean_quality 20.

The smoke test was repeated successfully:
- Samples processed: 12/12
- Trimmed FASTQ files: 12
- Reads retained before correction: 87,485
- Reads retained after correction: 87,485
- Additional low-quality bases trimmed: 1,997
- Additional reads discarded: 0
- Exit code: 0

Tail trimming removed additional bases from all 12
samples without reducing read retention.


Full-dataset and integrated container testing remain pending.
