# SCRUM3-17: PCA of the six IPs and scaling-factor table

## File
- `bin/pca_ips.py`

## What it answers
"Do the replicates agree?" (request, section 5). If they do, the 0-min IPs group
together, the 15-min IPs group together, and PC1 separates the two groups.

## Run it (after SCRUM3-14)
```bash
python3 bin/pca_ips.py \
  --counts test_data/counts.tsv \
  --size-factors test_out/size_factors.tsv \
  --outdir test_out
```
On the fake data, PC1 explains ~91% of the variation and splits 0 min from 15 min.

## Inputs
- `counts.tsv` from SCRUM3-13
- `size_factors.tsv` from SCRUM3-14

## Outputs
- `ip_scaling_pca.tsv`: one row per IP: sample_id, condition, library_size, size_factor, PC1, PC2
  (this is the request's table "each IP's scaling factor and PCA position")
- `pca_variance.tsv`: percent of variation explained by PC1 and PC2, for the plot's axis labels

## Validating the tables
`bin/validate_stat_tables.py` checks the statistical tables against `schemas/stat_tables.json`:
right columns in the right order, every `peak_id` unique and present in `counts.tsv`,
six IPs with no missing values, and no peak with an empty padj marked gained or lost.
It fails with a list of problems, so CI can run it.
```bash
python3 bin/validate_stat_tables.py \
  --results-dir test_out --counts test_data/counts.tsv --schema schemas/stat_tables.json
```
If the team's agreed schema differs, update `schemas/stat_tables.json`.

## Method
Counts divided by each IP's scaling factor, log2(x + 1), the 500 most variable peaks
(as DESeq2's plotPCA does), centred, PCA with numpy. Same peak filter as SCRUM3-14 (>= 10 reads).
