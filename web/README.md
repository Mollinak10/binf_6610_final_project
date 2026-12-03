# Web platform (SCRUM3-35 to 38)

A Dash app with four pages, driven by the pipeline registry in `pipelines.py`:

| Page | Story | What it does |
|---|---|---|
| Overview, pipeline picker | SCRUM3-35 | Choose ChIP-seq or variant calling; every page follows the choice |
| New run | SCRUM3-37 | Form built from the pipeline's fields; checks the samplesheet; records the run |
| Results | SCRUM3-38 | One section per question in the request (section 5), built from the run's output tables |
| Files | SCRUM3-36 | List, upload, download and delete files on S3, or a local folder without AWS |

## Run it
From the repository root:
```bash
pip install -r web/requirements.txt
python -m web.make_demo_results --outdir demo_results   # fake tables to try the Results page
python -m web.app                                       # open http://127.0.0.1:8050
python -m unittest discover -s tests -v
```

## Settings (environment variables)
- `WEB_DB`: SQLite file for run records (default `web_platform.sqlite`)
- `S3_BUCKET`, `S3_PREFIX`, `AWS_REGION`: use S3 on the Files page; without `S3_BUCKET` it uses `LOCAL_STORAGE_DIR` (default `web_storage/`)

## Adding a pipeline
Add an entry to `PIPELINES` in `pipelines.py`: its form fields and its results sections
(kinds: qc, peaks, volcano, pca, image, genes, motifs, files). No page code changes.

## What the Results page expects
It finds each table by file name anywhere under the results folder:
`alignment_stats.tsv` (SCRUM3-9), `peak_counts.tsv` (SCRUM3-12), `de_results_annotated.tsv` (SCRUM3-14 + SCRUM3-18), `ip_scaling_pca.tsv` and
`pca_variance.tsv` (SCRUM3-17), `gained_profile.png` (SCRUM3-19), `sea.tsv` (SCRUM3-22),
`multiqc_report.html` (SCRUM3-25). A missing table shows "Not in this run yet".

## Open points for the team
- `db.py` holds placeholder tables until the SQLite schema (SCRUM3-32/33) is merged.
- Starting the job on AWS Batch belongs to SCRUM3-27/31; the New run page records the run and stores its samplesheet.
- Confirm the column and file names above with SCRUM3-18, 19 and 22.
