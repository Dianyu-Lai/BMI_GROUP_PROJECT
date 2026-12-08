# Protein multiple sequence alignment

The real-protein workflow runs MAFFT, ClustalW or both, scores each output alignment and compares the scores in ungapped reference-sequence coordinates. Install [MAFFT 7](https://mafft.ddbj.nig.ac.jp/alignment/software/) and [ClustalW 2.1](https://www.theclustal.com/clustal2/) on `PATH`, or supply their paths with `--mafft-exe` and `--clustalw-exe`.

Run from `code/` after installing the [Python dependencies](../README.md#dependencies).

```text
python -m msa_alignment.real_data --input data/example/globins.fasta --reference-id P02144 --settings benchmark/results/scaw_revision/parameters.json --output-dir msa_alignment/results/globins_run
```

The output directory must be new. It receives the aligned FASTA files, per-column scores, effective settings, aligner logs and a reference-coordinate comparison. Use `--aligner mafft` or `--aligner clustalw` to run one aligner. The [bundled globin results](results/globins/) are also shown in the browser demo.

To test only the scorer, use either of the [precomputed globin alignments](../data/README.md#globin-scoring-example).
