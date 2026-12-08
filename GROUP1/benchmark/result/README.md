# Benchmark results

- [Benchmark 1 figures](figures/benchmark1/) summarize simulated alignments with known conservation patterns.
- [Benchmark 2 figures](figures/benchmark2/) summarize catalytic-site evaluation on Pfam alignments and include the short-motif supplement. The catalytic-site and short-motif panels use different test sets. This folder also contains the cross-benchmark 3-by-3 overview.
- [Raw results](raw_results.zip) contains the TSV tables, JSON settings and historical notes. Figures remain in the folders above.
- [Scoring runtime](runtime/scoring_summary.tsv) compares eleven scoring methods on the
  24 main synthetic test alignments and five catalytic-site test alignments.
  [Individual runs](runtime/scoring_by_alignment.tsv) and [run metadata](runtime/run.json)
  record the inputs and environment.

[plot.R](plot.R) reads tables directly from the ZIP. See the [benchmark guide](../README.md#plot-saved-results).
The archived READMEs link to adjacent tables and the project guides. Extract the ZIP into `benchmark/result/` to open those relative links from the extracted reports.

Run the timing comparison from `GROUP1/` in PowerShell:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
python -m benchmark.code.run_runtime
```

Each method is timed separately from the in-memory alignment to the score
vector with the primary 30% gap cutoff. Timing includes preprocessing and
scoring. FASTA reading, external alignment and accuracy metrics run outside
the timed calls. Each alignment gets one warm-up and three measured runs per
method. The summary takes the median across the per-alignment medians.
