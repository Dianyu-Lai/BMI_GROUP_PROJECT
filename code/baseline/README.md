# Conservation baselines

[`scoring_methods/rvne.py`](scoring_methods/rvne.py) implements Johansson and Toh's (2010) relative von Neumann entropy. [`scoring_methods/entropy.py`](scoring_methods/entropy.py) implements Shannon entropy, KL divergence, Jensen–Shannon divergence and adjusted entropy. [`scoring_methods/substitution.py`](scoring_methods/substitution.py) provides BLOSUM62 sum of pairs and substitution scores. [`scoring_methods/column_wise_scoring.py`](scoring_methods/column_wise_scoring.py) applies the entropy and substitution methods across MSA columns.

The methods use the shared FASTA reader, sequence weighting and column profiles in [`msa.py`](msa.py). Example alignments and reference matrices are in [`code/data/`](../data/).

Install the [Python dependencies](../README.md#dependencies) and run from `code/`.

```text
python -m baseline.cli score --input data/examples/small_alignment.fasta --method rvne
python -m baseline.cli baselines --input data/examples/small_alignment.fasta --reference-baselines
```

Both commands write TSV and accept `--output scores.tsv`. Higher RVNE scores indicate stronger conservation. The other baselines report variability. The RVNE command uses a default maximum gap fraction of 0.3.

[Batched RVNE and SCAW-RVNE](../scaw_rvne/README.md) use the same scoring command.
