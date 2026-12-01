# SCRUM3-14: Differential GR binding (15 min vs 0 min)

## Files
- `bin/differential_binding.py`: the analysis (PyDESeq2, library-size scaling)
- `bin/make_test_data.py`: makes a small fake dataset to test with until the real counts exist

## Try it with fake data
```bash
python3 bin/make_test_data.py --outdir test_data
python3 bin/differential_binding.py \
  --counts test_data/counts.tsv \
  --samplesheet test_data/samplesheet.csv \
  --library-sizes test_data/library_sizes.tsv \
  --outdir test_out
```
Expected: about 270 peaks gained. (With DESeq2's default scaling, the same data give
only ~10 gained and ~31 "lost", which is why we use library sizes.)

## What it needs from SCRUM3-13
- `counts.tsv`: columns `peak_id, chrom, start, end`, then one column per IP named by its `sample_id`
- `library_sizes.tsv`: columns `sample_id, library_size` (total kept reads per IP, after filtering)

## What it writes
- `de_results.tsv`: one row per tested peak: position, baseMean, log2FoldChange, pvalue, padj, status
  (`gained` / `lost` / `unchanged` / `no_padj`). Nearest gene is added later from SCRUM3-18.
- `size_factors.tsv`: each IP's library size and scaling factor (input to SCRUM3-17)

## Rules from the request
- Test only peaks with >= 10 reads over the six IPs
- Gained: padj < 0.05 and fold change > 1.5. Lost: padj < 0.05 and fold change < 1/1.5
- An empty padj is never counted as significant
