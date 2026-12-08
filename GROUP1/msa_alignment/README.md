# Protein multiple sequence alignment

The real-protein workflow runs an external aligner, scores each output alignment and compares the scores in ungapped reference-sequence coordinates.

## Alignment dependencies

Install [MAFFT 7](https://mafft.ddbj.nig.ac.jp/alignment/software/) or [ClustalW 2.1](https://www.theclustal.com/clustal2/) separately. The selected tool is required to process an unaligned FASTA. Both tools are required for the two-aligner comparison. Python and NumPy can score [precomputed alignments](../data/README.md#globin-scoring-example) directly.

| Where you run alignment | How to specify the executable |
| --- | --- |
| Browser server | Set `BMI3_MAFFT` or `BMI3_CLUSTALW` before running `python run_server.py`. |
| Command line | Pass `--mafft-exe` or `--clustalw-exe` to `python -m msa_alignment.real_data`. |
| Either | Make the executable discoverable on `PATH` and omit the override. |

## Run alignment from the command line

Open a terminal in the GROUP1 folder after installing the [Python dependencies](../README.md#dependencies). For a single aligner on Windows, replace the example executable path with your installation path.

```powershell
python -m msa_alignment.real_data --input data/example/globins.fasta --reference-id P02144 --aligner mafft --mafft-exe "C:\Tools\mafft-win\mafft.bat" --output-dir msa_alignment/results/globins_mafft_run
```

For ClustalW, use `--aligner clustalw --clustalw-exe "C:\Tools\ClustalW2\clustalw2.exe"` and a fresh output directory.

The following comparison uses both tools and the archived scoring settings. Make both tools discoverable on `PATH` or append both executable path flags.

```text
python -m zipfile -e benchmark/result/raw_results.zip benchmark/runs/archived
python -m msa_alignment.real_data --input data/example/globins.fasta --reference-id P02144 --settings benchmark/runs/archived/scaw_revision/parameters.json --output-dir msa_alignment/results/globins_run
```

The output directory must be new. It receives the aligned FASTA files, per-column scores, effective settings, aligner logs and a reference-coordinate comparison. Use `--aligner mafft` or `--aligner clustalw` to run one aligner. The [bundled globin results](results/) contain the archived summary, reference-coordinate scores and scoring settings. The browser's **Benchmarks** tab displays the bundled comparison.

To test only the scorer, use either of the [precomputed globin alignments](../data/README.md#globin-scoring-example).
