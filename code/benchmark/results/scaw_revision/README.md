# SCAW benchmark results

SCAW-RVNE is compared with segmentation-only estimates and a uniform seven-column window. All use the same RVNE parameters `(r,s1,s2)=(0.05,0.25,0.15)`, column mask and nongap coverage. SCAW uses penalty multiplier 1, radius 3 and center weight 1/2.

The RVNE settings maximized the equal-weight mean of Spearman and AUPRC among 56 candidates on the historical validation split. The selected setting achieved mean Spearman 0.827793 and mean AUPRC 0.981839 across 18 eligible validation families. This revision applies the dual-metric selection to the previously evaluated benchmark inputs.

## INDELible comparison

The browser displays 12 INDELible 1.03 families with 20 sequences and 120 ancestral sites each. They cover uniform conservation, variable blocks, short motifs, three-rate regions and indels. Final alignment lengths can differ when indels occur.

| Method | Spearman | AUPRC | Boundary F1 ±2 | Region IoU |
| --- | --- | --- | --- | --- |
| SCAW-RVNE (`v2`) | 0.6463 (n=10) | 0.8965 (n=10) | 0.4921 (n=12) | 0.5877 (n=12) |
| Segment mean (`v2_segment_mean`) | 0.7466 (n=8) | 0.6309 (n=10) | 0.4921 (n=12) | 0.5877 (n=12) |
| Uniform window (`fixed_uniform_7`) | 0.6551 (n=10) | 0.8882 (n=10) | N/A | N/A |

Undefined single-class or constant-profile cases are excluded separately for each metric; `n` is the eligible family count. Boundary F1 matches boundaries one-to-one within two alignment columns. Region IoU compares labels obtained from coverage-adjusted segment means with site truth.

The supplied tables also contain 32 historical core and 60 historical supplemental families generated with an independent-descendant simulator. These reuse previously examined data and are not newly independent test evidence. Binary thresholds were calibrated separately for each method on 24 historical validation families, with no fitting to the test or INDELible labels.

## Context-only timing

Median of three measured repetitions after a warm-up, with one OpenBLAS thread:

| Columns | Milliseconds |
| --- | ---: |
| 240 | 6.41 |
| 1,000 | 28.35 |
| 5,000 | 190.98 |

These timings cover the SCAW context stage only.

## Supplied files

| File | Contents |
| --- | --- |
| `families.tsv`, `summary.tsv` | Per-family metrics and cohort/scenario summaries. |
| `baseline_summary.tsv` | RVNE and column-only baselines on the same 12 INDELible inputs, using a shared mask and coverage multiplier. |
| `parameters.json` | Study settings and method-specific decision thresholds. |
| `inputs.tsv`, `fresh_inputs.zip` | Input fingerprints, alignments, truth labels and simulation metadata. |
| `validation_sensitivity.tsv` | Per-family penalty sensitivity on validation data; source for validation summaries. |
| `runtime.tsv` | Context-stage timing measurements. |

Only the nine files in this directory are retained for the current report,
browser, baseline recomputation and input provenance. Two obsolete records from
the initial revision were removed: `general_tuning_smoke.json` used different
RVNE/context settings, and `verification.json` referred to old test paths and
counts. Neither was consumed by the application or benchmark runners.

The redundant `validation_summary.tsv` was also removed after reproducing all
171 summary rows from the 72 rows in `validation_sensitivity.tsv` with
`run_rvne_benchmark.summarize` and `run_scaw_revision.METRICS` (counts, means and
standard deviations agree within 1e-12). A new `run_scaw_revision` run still
exports the validation summary as before; the checked-in report keeps only its
per-family source table to avoid storing both representations.

`fresh_inputs.zip` is the canonical input archive. The baseline comparison and
browser read it directly, so no extracted `fresh_inputs/` directory is required.
It preserves all 408 input and raw simulator files; extract it to a scratch
directory for inspection. See the [benchmark workflow guide](../../README.md)
for entry points, generation requirements and output retention.

The [project guide](../../../../README.md#published-baselines) describes the standalone baselines. The results quantify recovery of simulated evolutionary-rate regimes; they do not establish accuracy on experimentally annotated functional sites or broad generalization across phylogenies and alignment errors.
