# Benchmark workflows

Run commands from `code/` with Python 3.10+ and NumPy, as described in the
[project guide](../../README.md#dependencies). No `PYTHONPATH` setting is needed.
Generation requires INDELible 1.03; archived-input comparisons do not.

| Module (`python -m benchmark.<module>`) | Purpose |
| --- | --- |
| `run_benchmark` | Calibrate and test standalone baselines on rate or matched constraint inputs. The input helpers live in this module. |
| `run_rvne_benchmark` | Tune RVNE/context settings and evaluate held-out families, optional sweeps and runtime. |
| `run_supplemental_benchmark` | Evaluate generated manifests with frozen RVNE/context settings and per-method thresholds. |
| `run_scaw_revision` | Calibrate and evaluate current SCAW, segment-mean and uniform-window ablations. |
| `compare_scaw_baselines` | Recompute column-only baseline summaries from the archived fresh SCAW inputs, verifying fingerprints. |
| `plot_rvne` | Generate SVGs from `run_rvne_benchmark` test summaries and a newly simulated fixed-seed motif example. |

These entry points serve different workflows. Use `--help` for their existing
options. `metrics.py` and `rvne_evaluation.py` supply shared evaluation routines.

## Small end-to-end runs

```text
python -m benchmark.run_benchmark --size 8 --length 60 --seed 7 --reference-baselines
python -m benchmark.run_benchmark --size 8 --length 60 --seed 7 --suite constraint --reference-baselines
python -m data_generation --suite d --size 4 --length 24 --replicates 1 --output-dir /path/to/new-inputs
python -m benchmark.run_supplemental_benchmark --manifest /path/to/new-inputs/manifest.tsv --parameters results-parameters.json --output /path/to/new-results
```

The constraint suite uses the standard library only. The rate suite generates
separate calibration and test alignments with INDELible; add `--data-output` with
a new directory to keep their inputs and simulator provenance.
The supplemental example makes three families. Its parameter file must contain
the RVNE/context settings and thresholds for the `E*` methods present in
`run_rvne_benchmark.methods` and its named comparators; use the `parameters.json`
produced by `run_rvne_benchmark`, **not** the SCAW revision's three-method settings.
For example, `python -m benchmark.run_rvne_benchmark --mode tune --output
/path/to/new-tuning` creates that file at `/path/to/new-tuning/parameters.json`.
This uses the runner's full default training/validation cohort and parameter grid.

## Archived results and generated files

Keep the [SCAW study results](results/scaw_revision/README.md), including its
settings, fingerprints, per-family validation data and display summaries.
Obsolete smoke-test records and the reproducible validation aggregate are not
retained in the checked-in results; the results guide records why they were removed.
`results/scaw_revision/fresh_inputs.zip` is the canonical archive of all 12 fresh
families, including FASTA, truth, metadata and raw simulator files. Its `details/`
folder also contains the three supporting TSVs: per-family results, input
fingerprints and validation sensitivity. This leaves six files in the supplied
results directory, including its README. The baseline comparison and browser
read the archive directly; an extracted `fresh_inputs/` directory is unnecessary.
All 408 simulation files and the three detail tables were verified byte-for-byte
when packing them. Extract the archive to a scratch directory for inspection.

`run_scaw_revision --fresh-indelible` still writes both the raw directory and ZIP
in its new output folder. After a successful run, an extracted copy may be
removed only after verifying it against the archive. Keep new experiments in
separate output directories; existing output and overwrite rules are unchanged.
Baseline comparison accepts both packed detail tables and loose tables from new
runs, preferring loose tables when present.
Python `__pycache__/` directories are disposable and ignored by Git. Do not
remove source datasets or unique result artifacts as part of routine cleanup.

Run the focused automated checks with:

```text
python -B -m unittest discover -s benchmark/tests
python -B -m unittest discover -s rvne/tests
python -B -m unittest discover -s scaw_rvne/tests
python -B -m unittest discover -s data_generation/tests
```
