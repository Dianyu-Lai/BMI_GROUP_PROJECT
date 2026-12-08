# Benchmark workflows

Run commands from the GROUP1 folder with Python 3.10+ and NumPy, as described in the
[project guide](../README.md#dependencies). No `PYTHONPATH` setting is needed.
Generation requires INDELible 1.03; archived-input comparisons do not.

| Module (`python -m benchmark.code.<module>`) | Purpose |
| --- | --- |
| `benchmark1.run_benchmark` | Evaluate column baselines on rate or matched constraint inputs. Use `archive` to score the archived SCAW cohort. |
| `benchmark1.run_rvne_benchmark` | Evaluate RVNE on generated inputs or prepared manifests, or replay the archived SCAW ablation study. |
| `benchmark1.run_expansion` | Evaluate the family-paired study. Use `generate` to prepare a split manifest and alignments. |
| `benchmark2.replay` | Score the verified full-MSA cohort. Use `--pilot` for PF01177 or `expand` to prepare a larger cohort. |
| `benchmark2.build_dataset` | Build a cohort from source snapshots. Use `validate` to check an existing cohort. |
| `benchmark2.evaluate` | Score a built and validated cohort. See the [real-data workflow](code/benchmark2/README.md). |

The [Benchmark 1 code](code/benchmark1/) handles synthetic alignments and the [Benchmark 2 code](code/benchmark2/) handles verified Pfam cohorts. The files directly under `code/` supply shared scoring, metrics, statistics and file I/O.

See the [results index](result/README.md) for the figures and raw results.

## Plot saved results

Use R and the shared `benchmark/result/plot.R` command. Each input table supplies a
`method` column, a numeric value column, and one or two facet columns.
Read a table inside the ZIP with `ARCHIVE.zip::MEMBER`.
A filter takes the form `column=value,value`. Select one row per method within
each panel. With two facets, the first defines rows and the second defines columns.

```text
Rscript benchmark/result/plot.R benchmark/result/raw_results.zip::scaw_expansion_v1/summary.tsv benchmark/runs/plots/benchmark1_methods.png mean metric suite=main "metric=auprc,spearman"
Rscript benchmark/result/plot.R benchmark/result/raw_results.zip::real_world_v1/verified_followup/method_summary.tsv benchmark/runs/plots/benchmark2_catalytic_residues.png family_macro_mean metric gap_threshold=0.3 "metric=auprc_vs_unannotated,auroc_vs_unannotated"
```

For a comparison across datasets, put the existing values in a TSV with
`dataset`, `metric`, `method` and `value` columns and pass `dataset,metric` as
the facet argument. Leave unavailable values blank. The existing PNG and SVG
files record earlier comparisons and diagnostics.

## Family-paired SCAW benchmark

From the GROUP1 folder, score the bundled INDELible inputs. The default manifest is
`data/benchmark1/scaw_expansion_v1/manifest.tsv` and the default destination is
`benchmark/runs/scaw_expansion_v1/`. Use a new destination for each evaluation.

```text
python -m benchmark.code.benchmark1.run_expansion
```

The bundled dataset uses 50 sequences, 240 ancestral positions, six validation
families and 12 test families, with two replicates per family and condition.
To create a dataset with those defaults, run
`python -m benchmark.code.benchmark1.run_expansion generate`. It writes a new
dataset under `benchmark/runs/scaw_expansion_v1_inputs/`. Pass its manifest
explicitly with `--manifest` to score it. Generation requires INDELible. Use
`--indelible-bin` or `INDELIBLE_BIN` to configure its path.

Generate and score a small dataset with the following commands.

```text
python -m benchmark.code.benchmark1.run_expansion generate --output benchmark/runs/smoke_inputs --validation-families 2 --test-families 2 --replicates 1 --size 12 --length 40
python -m benchmark.code.benchmark1.run_expansion --manifest benchmark/runs/smoke_inputs/manifest.tsv --output benchmark/runs/smoke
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

The frozen settings come from [`parameter_tuning/results/parameters.json`](../parameter_tuning/results/parameters.json).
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

## Independent synthetic and real retuning

The `domain_retuning/` tables in the [raw results ZIP](result/raw_results.zip) compare
independently tuned RVNE and SCAW-RVNE on the original Benchmarks 1 and 2.
Both tuning domains are evaluated against the same benchmark inputs.

## Small end-to-end runs

```text
python -m benchmark.code.benchmark1.run_benchmark --size 8 --length 60 --seed 7 --reference-baselines
python -m benchmark.code.benchmark1.run_benchmark --size 8 --length 60 --seed 7 --suite constraint --reference-baselines
python -m data_generation --suite d --size 4 --length 24 --replicates 1 --output-dir /path/to/new-inputs
python -m benchmark.code.benchmark1.run_rvne_benchmark --manifest /path/to/new-inputs/manifest.tsv --parameters /path/to/new-benchmark/parameters.json --output /path/to/new-results
```

The constraint suite uses the standard library only. The rate suite generates
separate calibration and test alignments with INDELible; add `--data-output` with
a new directory to keep their inputs and simulator provenance.
The supplemental example makes three families. Evaluate them using the
`parameters.json` produced by the generated-input mode below. That file includes
decision thresholds for the `E*` methods and named comparators, calibrated on separate validation families.

```text
python -m benchmark.code.benchmark1.run_rvne_benchmark --parameters parameter_tuning/results/parameters.json --output /path/to/new-benchmark
```

Rerun the SCAW protocol with the archived RVNE parameters. This mode uses
INDELible to generate validation and held-out inputs and recalibrates the
thresholds. Add `--fresh-indelible` to generate the dedicated 12-family cohort
or repeat `--manifest` to include supplemental MSAs.

```text
python -m benchmark.code.benchmark1.run_rvne_benchmark --scaw-revision --output benchmark/runs/scaw_revision
```

See the [retuning workflow](../parameter_tuning/README.md) for selecting
parameters and reproducing the AUROC grid against the bundled MSAs.

## Archived results

[Browse the figures and download the raw results](result/README.md).
The results ZIP preserves the original run names. The separate
[INDELible input ZIP](../data/benchmark1/fresh_inputs.zip) contains the alignments,
site truth and simulator files for the 12 fresh families.

Rerun the baseline comparison using the bundled archive:

```text
python -m benchmark.code.benchmark1.run_benchmark archive --inputs data/benchmark1/fresh_inputs.zip --output baseline_summary_check.tsv
```

For a new run, pass `--results` to point to its output directory and
`--inputs` to override its input ZIP. New default outputs go under
`benchmark/runs/`.
