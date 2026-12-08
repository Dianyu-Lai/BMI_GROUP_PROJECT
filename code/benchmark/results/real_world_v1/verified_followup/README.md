# Benchmark 2 follow-up — four full Pfam alignments

This run covers M-CSA entries 3, 4 and 5 and excludes the original PF01177 pilot. The exact reference accession was absent from the four seed alignments. The official full alignments contained all three reference sequences. The replay verified their complete ungapped alignment intervals against the reviewed UniProt sequences and applied the existing deterministic selection policy to retain 500 sequences per family.

| Pfam family | Reference | Full MSA sequences | Verified sites | Scored sites at 30% gaps |
| --- | --- | ---: | ---: | ---: |
| PF00394 | P25006 | 54,318 | 4 | 3 |
| PF00450 | P08819 | 61,672 | 5 | 5 |
| PF02525 | P15559 | 34,028 | 3 | 3 |
| PF07732 | P25006 | 79,340 | 7 | 7 |

PDBe residue listings and SIFTS graph records agreed with M-CSA author coordinates, observed residues and the exact UniProt positions for all 19 sites. The separate M-CSA residue endpoint returned the same mappings. The [coordinate audit](verified_coordinates.tsv) retains author, assembly, label and alignment coordinates. The original wwPDB mmCIF files and recorded source fields are stored with the selected alignments in the [shared data directory](../../../../data/real_world/mcsa_pfam/). The full Stockholm downloads are recorded with release accessions, URLs and checksums in `alignment_sources.json`. [M-CSA residue records](https://www.ebi.ac.uk/thornton-srv/m-csa/api/residues/?format=json&entries.mcsa_ids=3%2C4%2C5)

The 30% gap threshold retains 707 columns, including 18 known positives and 689 unannotated background columns. At 50%, it retains 813 columns, including 19 known positives and 794 background columns. All 11 methods use the same eligible columns and frozen parameters. [Family metrics](metrics_by_family.tsv) · [Method summaries](method_summary.tsv) · [Paired comparisons](pairwise_comparison.tsv)

PF00394 and PF07732 share both a reference protein and Pfam clan. The point estimates average families equally. The exploratory intervals resample the three reference accessions and keep both P25006 domains together. Their uncertainty and any method ordering apply to this small cohort.

To reproduce scores from the included selected alignments, run `python -m benchmark.real_world.replay_followup` from `code/`. To repeat the original 500-sequence selection using the full downloads in the local repository, run:

```text
python -m benchmark.real_world.replay_followup --full-alignments data/real_world/mcsa_pfam/raw/full_alignments
```

The source manifest gives the filenames, URLs and checksums for restoring the raw downloads in another checkout.

The public M-CSA catalogue reported 1,003 entries. That is an entry count, and the total number of eligible Pfam families remains unmeasured. The complete catalogue acquisition is still pending because Python HTTPS is blocked in this workspace. These four families were acquired through official browser downloads and the corresponding observed records.
