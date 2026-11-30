# Original RVNE

The reference implementation of Johansson and Toh's (2010) relative von Neumann entropy is in [`scoring/rvne.py`](src/msa_conservation/scoring/rvne.py). This package also provides the shared FASTA reader, sequence weighting, column profiles and the scoring command-line entry point.

Install the [Python dependencies](../../README.md#dependencies) and run from `code/`.

```text
python -m rvne.src.msa_conservation.cli score --input rvne/data/examples/small_alignment.fasta --method rvne
```

Scores are written as TSV. Higher scores indicate stronger conservation. Use `--output scores.tsv` to save them to a file. The default maximum gap fraction is 0.3.

[Batched RVNE and SCAW-RVNE](../scaw_rvne/README.md) use the same scoring command.
