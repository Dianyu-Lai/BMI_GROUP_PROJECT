# SCAW benchmark results

SCAW-RVNE is compared with segmentation-only estimates and a uniform seven-column window. All use the same RVNE parameters `(r,s1,s2)=(0,0.1,0)`, column mask and nongap coverage. SCAW uses penalty multiplier 1, radius 3 and center weight 1/2.

## INDELible comparison

The browser displays 12 INDELible 1.03 families with 20 sequences and 120 ancestral sites each. They cover uniform conservation, variable blocks, short motifs, three-rate regions and indels. Final alignment lengths can differ when indels occur.

| Method | Spearman | AUPRC | Boundary F1 ±2 | Region IoU |
| --- | --- | --- | --- | --- |
| SCAW-RVNE (`v2`) | 0.6463 (n=10) | 0.8986 (n=10) | 0.4921 (n=12) | 0.5731 (n=12) |
| Segment mean (`v2_segment_mean`) | 0.7546 (n=8) | 0.6099 (n=10) | 0.4921 (n=12) | 0.5731 (n=12) |
| Uniform window (`fixed_uniform_7`) | 0.6553 (n=10) | 0.8932 (n=10) | N/A | N/A |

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
| `validation_sensitivity.tsv`, `validation_summary.tsv` | Penalty sensitivity on validation data. |
| `runtime.tsv` | Context-stage timing measurements. |

The [project guide](../../../../README.md#published-baselines) describes the standalone baselines. The results quantify recovery of simulated evolutionary-rate regimes; they do not establish accuracy on experimentally annotated functional sites or broad generalization across phylogenies and alignment errors.
