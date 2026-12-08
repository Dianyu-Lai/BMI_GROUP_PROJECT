# Improved RVNE scoring

[`rvne_optimized.py`](rvne_optimized.py) batches the original RVNE calculation and caches the background matrix logarithm. [`scaw.py`](scaw.py) estimates conservation using neighbouring scores within each inferred segment.

Install the [Python dependencies](../README.md#dependencies) and run from the GROUP1 folder.

```text
python run_scaw_rvne.py --method rvne-optimized
python -m zipfile -e benchmark/result/raw_results.zip benchmark/runs/archived
python run_scaw_rvne.py --settings benchmark/runs/archived/scaw_revision/parameters.json --output scores.tsv --segments-output segments.tsv
```

The final command uses the benchmark's archived settings. SCAW uses a radius of three columns clipped at segment boundaries and a default penalty multiplier of 1. Use `--penalty-scale` to override the multiplier. The [benchmark guide](../benchmark/README.md) documents the comparison and included data.
