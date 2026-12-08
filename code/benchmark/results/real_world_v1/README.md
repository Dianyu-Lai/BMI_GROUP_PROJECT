# Benchmark 2 results

| Cohort | Results |
| --- | --- |
| PF01177 seed pilot | [Method metrics](pilot_pf01177/pilot_metrics_by_method.tsv), [validation report](pilot_pf01177/pilot_validation.json) |
| Four-family full-alignment evaluation | [Coverage, method comparison and coordinate audit](verified_followup/README.md) |

## Verified PF01177 pilot

One M-CSA entry with qualifying mechanism-level experimental evidence was reviewed. Its reference is the reviewed Swiss-Prot accession P56868. The candidate Pfam family PF01177.29 (clan CL0399) has a usable seed alignment, with 133 distinct sequences and 360 alignment columns. InterPro reports the domain at residues 3–204 and the exact Stockholm reference row spans residues 3–209. The mean gap fraction before column filtering is 40.4% across the selected alignment.

The M-CSA and PDBe structures agree at six observed residues of chain A in 1B73. PDBe's residue-level SIFTS graph response agrees in amino acid and UniProt position for all six. M-CSA records author chain A and assembly chain AA for the Glu147 annotation. Stockholm column replay checks every coordinate against the exact UniProt sequence, reusing the released seed alignment. Thus six of six manually curated sites map, with five evaluated at the 30% gap cutoff. See [observed coordinates](../../../data/real_world/mcsa_pfam/PF01177_coordinates.tsv) and [source receipts](../../../data/real_world/mcsa_pfam/PF01177_sources.json).

| UniProt residue | Seed alignment column |
| --- | ---: |
| Asp7 | 14 |
| Ser8 | 15 |
| Cys70 | 140 |
| Glu147 | 274 |
| Cys178 | 314 |
| His180 | 316 |

The method table includes all 11 methods for both gap thresholds. On the primary 30% mask there are 5 positives and 185 unannotated background columns. At 50%, there are 5 positives and 193 background columns. At 30%, SCAW-RVNE achieved an AUROC of 0.834, AUPRC of 0.222 and top-10% recall of 40%. Published RVNE achieved 0.872, 0.416 and 60% on those metrics. Estimating between-family uncertainty and comparing trends with the synthetic benchmark require a broader cohort. Experiment types and publication IDs for the pilot are listed in the source receipts.

## Catalogue acquisition status

This workspace's Python HTTPS requests failed with Windows socket permission error 10013 before the first M-CSA page could be cached. The official records, structure and alignment used above were inspected or downloaded through the browser. The pilot replay validates the manually documented coordinate chain and uses the real alignment. The catalogue builder's separate SIFTS XML and batch acquisition path still requires execution in an environment with access to the source endpoints. No catalogue-level dataset size, attrition counts, method estimates, confidence intervals, or figures have been generated. The automated end-to-end test uses labelled test fixtures and checks byte-for-byte replay.

The [reproduction guide](../../real_world/README.md) covers the runnable acquisition, validation, evaluation, plotting and pilot replay commands. A successful catalogue evaluation writes `metrics_by_instance.tsv`, `metrics_by_family.tsv`, `method_summary.tsv`, `pairwise_comparison.tsv`, `positive_site_ranks.tsv`, `column_scores.tsv`, `mapping_summary.tsv` and `validation_summary.json` here.
