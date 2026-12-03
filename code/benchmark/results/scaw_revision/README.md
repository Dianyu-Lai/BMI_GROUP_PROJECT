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
| `summary.tsv` | Cohort/scenario summaries for SCAW and its ablations. |
| `baseline_summary.tsv` | RVNE and column-only baselines on the same 12 INDELible inputs, using a shared mask and coverage multiplier. |
| `parameters.json` | Study settings and method-specific decision thresholds. |
| `runtime.tsv` | Context-stage timing measurements. |
| `fresh_inputs.zip` | All simulation inputs and supporting result tables, organized as below. |

The directory contains just these five data files and this README. The four
loose data tables/settings files serve the browser directly; the archive holds
the detailed evidence together:

```text
fresh_inputs.zip
  81101/ ... 81206/                  12 families: FASTA, truth, metadata and raw runs
  details/families.tsv               312 per-family/method result rows
  details/inputs.tsv                 104 input fingerprints and dimensions
  details/validation_sensitivity.tsv 72 per-family validation sensitivity rows
```

The archive retains all 408 original simulation files plus the three detail
tables, with their contents unchanged. The browser reads the family inputs
directly, and the baseline comparison reads the two required detail tables
without extraction. To inspect the supporting tables, extract only `details/`
to a scratch directory. Baseline comparison also accepts the original loose
`families.tsv` and `inputs.tsv` layout produced by new benchmark runs; loose
tables take precedence if both representations exist.

Obsolete smoke-test records are not retained. The redundant validation aggregate
is reproducible from all 72 rows in `details/validation_sensitivity.tsv` with
`run_rvne_benchmark.summarize` and `run_scaw_revision.METRICS` (counts, means and
standard deviations of all 171 summary rows were verified within 1e-12).

New `run_scaw_revision` runs still export their original loose result files and
input archive, preserving the existing output layout. This compact arrangement
applies to the supplied report. See the [benchmark workflow guide](../../README.md)
for entry points, generation requirements and output retention.

The [project guide](../../../../README.md#published-baselines) describes the standalone baselines. The results quantify recovery of simulated evolutionary-rate regimes; they do not establish accuracy on experimentally annotated functional sites or broad generalization across phylogenies and alignment errors.
