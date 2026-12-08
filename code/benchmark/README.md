# Benchmark workflows

Run commands from `code/` with Python 3.10+ and NumPy, as described in the
[project guide](../README.md#dependencies). No `PYTHONPATH` setting is needed.
Generation requires INDELible 1.03; archived-input comparisons do not.

| Module (`python -m benchmark.<module>`) | Purpose |
| --- | --- |
| `run_benchmark` | Calibrate and test standalone baselines on rate or matched constraint inputs. The input helpers live in this module. |
| `run_rvne_benchmark` | Evaluate frozen RVNE/context settings on held-out families and report runtime and optional sweeps. |
| `run_supplemental_benchmark` | Evaluate generated manifests with frozen RVNE/context settings and per-method thresholds. |
| `run_scaw_revision` | Evaluate the archived SCAW study settings against segment-mean and uniform-window ablations. |
| `compare_scaw_baselines` | Recompute column-only baseline summaries from the archived fresh SCAW inputs, verifying fingerprints. |
| `plot_rvne` | Generate SVGs from `run_rvne_benchmark` test summaries and a newly simulated fixed-seed motif example. |
| `generate_expansion`, `run_expansion`, `plot_expansion` | Generate and evaluate the family-paired study below, then plot saved tables. |
| `real_world.replay_pilot`, `real_world.replay_followup` | Reproduce Benchmark 2 on the five verified Pfam families. See the [inputs and workflow](real_world/README.md) and [saved results](results/real_world_v1/README.md). |

These entry points serve different workflows. Use `--help` for their existing
options. `metrics.py` and `rvne_evaluation.py` supply shared evaluation routines.

See the [benchmark overview](results/overview/README.md) for the workflow diagram and current figures for the simulated and curated catalytic-residue evaluations.

## Family-paired SCAW benchmark

From `code/`, generate INDELible inputs, score them and draw the SVGs. Each
generation or evaluation command requires a new destination directory. Pass
`--indelible-bin` or set `INDELIBLE_BIN` when the executable is unavailable on
`PATH` or at the project-local default.

```text
python -m benchmark.generate_expansion
python -m benchmark.run_expansion
python -m benchmark.plot_expansion
```

The defaults generate `data/benchmark/scaw_expansion_v1/manifest.tsv` and
write `benchmark/results/scaw_expansion_v1/`. This run uses 50 sequences, 240
ancestral positions, six validation families and 12 test families, with two
replicates per family and condition. Reproduce the complete pipeline at small
scale with the following commands.

```text
python -m benchmark.generate_expansion --output data/benchmark/smoke --validation-families 2 --test-families 2 --replicates 1 --size 12 --length 40
python -m benchmark.run_expansion --manifest data/benchmark/smoke/manifest.tsv --output benchmark/results/smoke
python -m benchmark.plot_expansion --results benchmark/results/smoke
```

| Suite | Design and question |
| --- | --- |
| Main | Variable-rate blocks at three divergences. Compare paper RVNE `(0.8, 0.8, 0.8)`, column-wise RVNE with frozen retuned parameters, and full SCAW with the same retuned parameters. |
| Motif | One central 3-, 5-, or 8-residue conserved motif in a high-rate background. Report AUPRC, IoU and motif recall for each length. IoU uses all aligned positions, with unscored positions counted as unpredicted. |
| Indel | Keep the three-rate substitution design fixed. Calibrate INDELible insertion and deletion rates toward 3%, 12% and 25% occupancy on a separate pilot family, using the existing simulator and gap targets. Freeze those rates for every validation and test MSA. Plot against measured gap percentages. |
| Mutation | Set relative rates to 0.06, 0.32 and 1.00. Keep the binary conserved cutoff at 0.18. Report Spearman between rate and negative conservation score and each pairwise AUROC with the faster rate as the positive class. |

The main suite also crosses segmentation with center weighting. A uses an
unclipped local window, B clips the window at estimated segment boundaries,
C adds the 0.5 center weight to the unclipped window, and D combines both
mechanisms. Radius 3 and the same retuned profile apply to all four. A and B
use a uniform spatial kernel. All four keep the existing coverage weights and
center-coverage adjustment. The unsmoothed retuned RVNE is shown as a separate
reference. Segmentation sees the score profile and coverage only.

The frozen settings come from [`parameter_retuning/results/parameters.json`](../parameter_retuning/results/parameters.json).
Benchmark generation uses separate seeds from the parameter search. A family
and its replicates stay in one split. Thresholds maximize Youden's J on pooled
scorable validation columns for each suite and method, with ties resolved in
favor of the higher threshold. The cutoff stays fixed across test conditions
within that suite. Scores use the same Henikoff weighting and 30% column gap
filter across methods. AUPRC is average precision. The primary Spearman metric
uses the simulator's conservation target. Sensitivity, specificity and ranking
metrics use scored sites, and `scored_fraction` gives their coverage.

For each contrast, first average replicate differences within each family on
the shared valid replicates. Each suite reports B−A, C−A, D−B, D−C, the direct
comparison D−A and the interaction `(D−B)−(C−A)`. Report mean and median family differences, wins, ties and
losses, with a 95% percentile interval from 10,000 resamples of families. At
least two valid families are needed for an interval. The paired tables list
invalid families and excluded replicates. Intervals describe variation across
synthetic families under this design.

For a custom run, supply `--manifest`, `--output` and optionally `--parameters`
with matching retuning provenance. Use the generated manifest header as a
template. Required fields are `dataset_id`, `family_id`, `replicate_id` (positive
integer), `split` (`validation` or `test`), `suite`, `condition`, `seed`, `size`,
`length`, `fasta` and `truth`. Use `all` for the main and mutation conditions,
the residue count for motif conditions and the chosen regime for indel conditions.
Paths are relative to the manifest. The truth TSV needs one row per aligned
column with `position` (1-based), `rate`, `conservation`, `conserved` and
`boundary_before`. Each test suite needs validation columns from both classes.

| Output | Contents |
| --- | --- |
| `inputs.tsv`, `run.json`, `thresholds.tsv` | Split manifest and input hashes, settings provenance and fitted cutoffs |
| `replicates.tsv`, `families.tsv`, `summary.tsv` | Per-MSA metrics, within-family means and family-level macro averages |
| `paired_families.tsv`, `paired_summary.tsv` | Family contrasts, exclusions, confidence intervals and win/tie/loss counts |
| `*.svg` | Method comparison, factorial ablation, paired differences and the three targeted evaluations |

## Independent synthetic and real retuning

The [domain retuning results](results/domain_retuning/README.md) compare
independently tuned RVNE and SCAW-RVNE on the original Benchmarks 1 and 2.
Both tuning domains are evaluated against the same benchmark inputs.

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
The supplemental example makes three families. It uses the `parameters.json`
written by `run_rvne_benchmark`, which contains decision thresholds for the
`E*` methods and named comparators. Supply [the retuning settings](../parameter_retuning/results/parameters.json)
to the benchmark runner to produce these thresholds on its validation split.

```text
python -m benchmark.run_rvne_benchmark --parameters parameter_retuning/results/parameters.json --output /path/to/new-benchmark
```

See the [retuning workflow](../parameter_retuning/README.md) for selecting
parameters and reproducing the AUROC grid against the bundled MSAs.

## Archived results and generated files

Keep the [SCAW study results](results/scaw_revision/README.md), including its
settings, fingerprints, per-family validation data and display summaries.
Obsolete smoke-test records and the reproducible validation aggregate are not
retained in the checked-in results; the results guide records why they were removed.
[`data/benchmark/fresh_inputs.zip`](../data/benchmark/fresh_inputs.zip) is the canonical archive of all 12 fresh
families, including FASTA, truth, metadata and raw simulator files. Its `details/`
folder also contains the three supporting TSVs: per-family results, input
fingerprints and validation sensitivity. The baseline comparison and browser
read the archive directly.
All 408 simulation files and the three detail tables were verified byte-for-byte
when packing them. Extract the archive to a scratch directory for inspection.

`run_scaw_revision --fresh-indelible` still writes both the raw directory and ZIP
in its new output folder. After a successful run, an extracted copy may be
removed only after verifying it against the archive. Keep new experiments in
separate output directories; existing output and overwrite rules are unchanged.
Use this command to recompute the archived baseline comparison and write a separate summary file.

```text
python -m benchmark.compare_scaw_baselines --results benchmark/results/scaw_revision --output baseline_summary_check.tsv
```

The comparison reads new runs' ZIPs from their result directories by default.
Use `--inputs` to point it to a different ZIP. Loose detail tables take precedence
over the packed tables.
Python `__pycache__/` directories are disposable and ignored by Git. Do not
remove source datasets or unique result artifacts as part of routine cleanup.

Run the focused automated checks with:

```text
python -B -m unittest discover -s benchmark/tests
python -B -m unittest discover -s baseline/tests
python -B -m unittest discover -s scaw_rvne/tests
python -B -m unittest discover -s data_generation/tests
```
