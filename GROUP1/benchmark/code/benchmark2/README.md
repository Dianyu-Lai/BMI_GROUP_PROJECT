# Benchmark 2 — catalytic residue conservation in real protein families

Benchmark 2 asks how highly conservation scores rank curated catalytic residues in real Pfam alignments. The synthetic benchmark supplies designed position labels and controlled mutation conditions. M-CSA supplies catalytic annotations on particular real reference proteins, with heterogeneous coverage and provenance. The evaluation unit is one UniProt accession and one continuous Pfam domain interval. Compatible annotations from multiple M-CSA entries share an instance. Distinct references in the same family keep their own labels.

## Replay the verified cohorts

From the GROUP1 folder, with Python 3.10+ and `numpy>=1.26,<3` installed, run:

```text
python -m benchmark.code.benchmark2.replay --pilot
python -m benchmark.code.benchmark2.replay
```

The offline pilot reads the published PF01177 seed, the P56868 sequence, the 1B73 structure and six manually cross-checked M-CSA/PDBe/SIFTS/Pfam correspondences. Its separate outputs are recorded under `real_world_v1/pilot_pf01177/` in the [raw results ZIP](../../result/raw_results.zip).

The PF01177 seed and the four selected full-alignment FASTAs share [`data/benchmark2/mcsa_pfam/`](../../../data/benchmark2/mcsa_pfam/) with their source files. Both replays read that directory by default. The four-family report in `real_world_v1/verified_followup/` gives the command for reselecting sequences from the original full alignments.

The [eight-family expansion](../../../data/benchmark2/mcsa_pfam/expanded_v2/README.md)
contains seven distinct reference proteins. The [ten-family follow-up](../../../data/benchmark2/mcsa_pfam/expanded_v3/README.md)
contains nine. Use the corresponding partition manifest for matched calibration
and held-out evaluation. The default replay uses the original four-family comparison.

## Build and evaluate a cohort

Use a network-enabled Python environment for acquisition. The API-built cohort has its own manifests and processed alignments. Use a separate data directory from the bundled replay inputs. Start with the bounded pilot, then use a new directory for the full catalogue.

```text
python -m benchmark.code.benchmark2.build_dataset --pilot --data benchmark/runs/pfam_api_pilot
python -m benchmark.code.benchmark2.build_dataset validate --data benchmark/runs/pfam_api_pilot
python -m benchmark.code.benchmark2.build_dataset --data benchmark/runs/pfam_api_catalogue
python -m benchmark.code.benchmark2.build_dataset validate --data benchmark/runs/pfam_api_catalogue
python -m benchmark.code.benchmark2.evaluate --data benchmark/runs/pfam_api_catalogue --output benchmark/runs/pfam_api_evaluation
```

`--entries 1 3 4` selects explicit M-CSA IDs. Use the same IDs and options with `--offline` to replay the build from its cached sources. The builder follows returned pagination links and verifies counts when supplied. The M-CSA residues endpoint can return one bare JSON list. The builder cross-checks entries with bundled residue annotations against the separate residue response. Source snapshots store acquisition timestamps, checksums, URLs and available release headers. The dataset manifest stores file checksums, software versions, source coverage, Pfam alignment accession versions and filtering parameters. A change to an upstream release requires a new data directory to keep each cache coherent. The full Pfam archive is unnecessary for the default retrieval path.

## Evidence and coordinates

1. **M-CSA.** Download curated `/entries/` and `/residues/` records. Preserve their raw metadata, all role classes and evidence references, and restrict the PDB and UniProt join to their reference mappings. The documented homologues export has no part in positive labeling. The strict policy requires at least one PubMed- or DOI-identified reference classified as direct experimental, structural or mutagenesis evidence. Keep computational, homology and unknown evidence classes in the audit. Scope records identify residue-, entry-, reaction- or mechanism-level evidence. Edit `evidence.json` by supplying a reviewed copy through `--evidence`; use the same policy throughout a cohort.
2. **UniProt and structures.** Load exact UniProt accessions and sequences. Download experimental mmCIF and PDBe structure metadata and residue listings. Match the author chain, author number and insertion code to one label chain and label sequence number. Independently look up the corresponding observed SIFTS XML residue, match the curated, structural and UniProt amino acids, and check the original UniProt position when M-CSA supplies it. Preserve assembly coordinates separately. Missing, conflicting, modified, unobserved and ambiguous cases receive an audit status. Direct M-CSA coordinates require the same cross-check as inferred SIFTS coordinates.
3. **Pfam.** Use continuous InterPro Pfam assignments on the exact reference. Prefer the individual full Stockholm download and try the individual seed when the full is missing, above the per-download limit, lacks the verified reference or fails coverage and minimum sequence checks. The endpoint is the InterPro Alignment tab's Download link. Accept a reference only when an accession or UniProt entry name and row coordinates match a unique sequence whose complete ungapped contents equal the corresponding UniProt interval. The row must overlap at least 80% of the larger interval, with exact bounds preferred. Use the row's actual non-gap column order within the InterPro domain. This accommodates adjacent domain boundary differences and internal gaps. Missing reference rows are excluded. Profile-HMM insertion was considered as a fallback. It would require separately validated coordinate remapping and is outside the strict release implemented here.
4. **Sequence quality.** Prefer structured Pfam families and domains, accepting repeats only when they satisfy the same structural anchor and interval requirements. Require five distinct aligned sequences and at least one positive and one background column at 30% gaps. Keep the reference, remove identical aligned sequences and deterministically cap the dataset at 500 sequences per instance by default. Retain the original alignment column order. Family manifest rows include the reference organism and available Pfam clan. To supplement clan coverage, pass an official release-matched `Pfam-A.clans.tsv.gz` with `--clans`. Full taxonomic distributions and standalone disorder predictions are outside this release.
5. **Swiss-Prot.** Independently extract reviewed exact-coordinate active-site, binding-site, site and mutagenesis features carrying `ECO:0000269`. Preserve feature types, evidence, source references and coordinates. Features are evaluated separately on the M-CSA reference-domain cohort. The benchmark reports annotation overlap on this shared cohort, so it is an independent annotation source rather than an independent family sample. Ranges remain in the feature table and only single-coordinate features enter column metrics.

The `raw/` tree contains M-CSA, UniProt, Pfam, PDBe and SIFTS snapshots. `processed/msas/` holds the selected alignments and `processed/annotations/` holds positive-unlabeled column labels and Swiss-Prot features. `manifests/` contains the family manifest, normalized M-CSA entries, residue labels, the mapping audit, candidate exclusions and the versioned dataset manifest. A source outage or incomplete response stops acquisition with a diagnostic. Explicit misses and uncertain mappings remain visible in exclusions. The validator rechecks checksums, source-chain identity, structural correspondence, alignment coordinates and primary eligibility before evaluation.

## Metrics and limitations

Use one selected MSA for all methods. The base mask contains columns at which the reference has a residue within the Pfam domain and the site profile passes the gap and canonical-residue checks. All methods use the same finite-score intersection and the output records any undefined scores. Henikoff weights enter shared profile scorers and standalone pairwise baselines. The existing AL2CO variance comparator uses unweighted profiles, and ClustalW consensus uses residue groups. Both retain the benchmark's shared coverage and mask. RVNE uses the published `(0.8, 0.8, 0.8)` and the frozen retuned `(0.1, 0.5, 0.4)` settings. SCAW-RVNE uses the retuned RVNE settings and the saved SCAW context. The benchmark fits no parameters. Compare the prespecified 30% primary and 50% sensitivity masks. The builder's `--max-gap` option sets the primary quality threshold for an independently specified cohort.

Ranking metrics use the top `ceil(p × N)` columns at `p=5%` and `10%`. Ties earn fractional recovery at the cutoff and receive average ranks. Precision is apparent precision among annotated sites. AUROC and average precision summarize known positives versus unannotated background. Unannotated residues may be functional. Prevalence is given alongside each result. Role subsets retain the original role overlap and remove other known positive columns from the background. Results with insufficient labels have a reason and blank metrics.

Instance metrics are averaged within each Pfam family, then macro-averaged across families. Paired method differences use the same valid instances within each family and report wins, ties and losses. Confidence intervals resample intact families with 10,000 draws and a fixed seed. Blank intervals indicate fewer than two valid families. Clan IDs expose related families and can inform interpretation of family-level intervals. Treat estimates as specific to available reference structures, alignments and literature. Evidence can apply to a mechanism as a whole, and catalytic role conservation covers a narrower question than general functional conservation. Seed representation, residual sequence redundancy and heterogeneous family coverage can affect ranks.

## Sources and reuse

M-CSA distributes its annotations under CC BY 4.0. The wwPDB archive makes deposited PDB data available under CC0. Cite M-CSA and the primary mechanism publications, UniProt, Pfam/InterPro, PDBe/SIFTS and the structure depositions. Per-file source identities and versions are retained where exposed. Consult each source's terms when redistributing the combined release.

- [M-CSA download and API](https://www.ebi.ac.uk/thornton-srv/m-csa/download/)
- [InterPro and Pfam downloads](https://interpro-documentation.readthedocs.io/en/latest/download.html)
- [Pfam FTP files and release notes](https://pfam-docs.readthedocs.io/en/latest/ftp-site.html)
- [UniProt copyright and reuse](https://www.uniprot.org/help/license)
- [PDBe SIFTS residue-level downloads](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html)
- [RCSB PDB citation and data usage policies](https://www.rcsb.org/pages/policies)
