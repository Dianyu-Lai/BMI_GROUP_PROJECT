# Conservation baselines

| Module | Purpose |
| --- | --- |
| [existing_methods.py](existing_methods.py) | Original RVNE, Shannon entropy, KL divergence, Jensen–Shannon divergence, adjusted entropy, and BLOSUM62 sum of pairs. |
| [blosum62.py](blosum62.py) | Shared BLOSUM62 background frequencies, substitution scores, and severity. |
| [column_wise_scoring.py](column_wise_scoring.py) | Aligned FASTA parsing, Henikoff weights, and column profiles. |
| [cli.py](cli.py) | Command-line scoring and TSV output. |

Install the [Python dependencies](../README.md#dependencies) and run from the GROUP1 folder.

    python -m baseline.cli score --input data/example/small_alignment.fasta --method rvne
    python -m baseline.cli baselines --input data/example/small_alignment.fasta --reference-baselines

Both commands write TSV to standard output. Use --output scores.tsv to write to a file. Higher RVNE scores indicate stronger conservation. The classical baselines report variability, where higher scores indicate more variable sites. The RVNE command excludes columns with more than 30% gaps by default.

The same CLI supports [batched RVNE and SCAW-RVNE](../scaw_rvne/README.md).
