# Improved RVNE scoring

[`rvne_optimized.py`](rvne_optimized.py) batches the original RVNE calculation and caches the background matrix logarithm. [`scaw.py`](scaw.py) estimates conservation using neighbouring scores within each inferred segment.

Install the [Python dependencies](../README.md#dependencies) and run from `code/`.

```text
python run_scaw_rvne.py --method rvne-optimized
python run_scaw_rvne.py --settings benchmark/results/scaw_revision/parameters.json --output scores.tsv --segments-output segments.tsv
```

The second command uses the benchmark's frozen settings. SCAW uses a radius of three columns clipped at segment boundaries and a default penalty multiplier of 1. Use `--penalty-scale` to override the multiplier. The [SCAW benchmark report](../benchmark/results/scaw_revision/README.md) documents the comparison and included data.
