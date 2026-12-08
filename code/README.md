# BMI3 Protein Conservation Scoring

BMI3 Algorithms ICA Group 1 implements relative von Neumann entropy (RVNE), an exact batched version, and segment-constrained contextual scoring (SCAW-RVNE) for protein multiple sequence alignments (MSAs). The project includes published baselines, synthetic data with known site labels, and a browser interface.

## Quick start

Extract `code.zip`, open a terminal in the extracted `code/` directory, and run the following commands. Use Python 3.10 or newer.

```text
python -m pip install "numpy>=1.26,<3"
python run_scaw_rvne.py
python run_tests.py
```

The scoring command prints a per-site TSV for the bundled example using SCAW-RVNE. The test runner exercises the scorers, input datasets, evaluation, and frontend. It skips INDELible integration tests when the executable is unavailable and HTTP integration tests when the environment blocks loopback connections.

To launch the browser demo, run `python run_server.py` and open [http://127.0.0.1:8765/](http://127.0.0.1:8765/). Press Ctrl+C in the terminal to stop it.

## Dependencies

Use **Python 3.10+** and **NumPy >=1.26,<3** for RVNE, SCAW-RVNE and the browser. The standalone baselines use the Python standard library. The following executables are optional for the quick start.

- To generate new synthetic MSAs, install **INDELible 1.03** using the [generation setup](data_generation/README.md#install-and-configure).
- To align unaligned proteins, install **MAFFT 7** or **ClustalW 2.1** on `PATH`. The browser also accepts executable paths through `BMI3_MAFFT` or `BMI3_CLUSTALW`. See the [alignment guide](msa_alignment/README.md).

## Browser demo

Run `python run_server.py --port 8766` to use a different port.

- In **Analyze**, select a bundled example or upload an aligned FASTA, choose RVNE or SCAW-RVNE, then click **Score alignment**. Choose **UniProt globins · MAFFT aligned** to test real protein sequences without installing an aligner.
- In **Generate MSA**, generate a synthetic alignment with INDELible. Download its FASTA and site-truth TSV or select **Use this MSA** to analyze it.
- In **Benchmarks**, view supplied method comparisons, ablations, timings and globin profiles offline.

Results include downloadable site scores, effective settings and SCAW segments. The demo accepts up to 500 sequences, 2,000 aligned columns and a 1 MiB FASTA. Downloads expire after 30 minutes or when the server restarts.

## Command-line scoring

Run the following commands from `code/` in PowerShell, CMD or a Unix shell.

```text
python run_scaw_rvne.py --input data/example/small_alignment.fasta --output scores.tsv --segments-output segments.tsv
python run_scaw_rvne.py --input data/example/small_alignment.fasta --method rvne
```

The input is an aligned protein FASTA. Site and segment coordinates are one-based and inclusive. Higher RVNE and SCAW scores indicate stronger conservation. The final score includes nongap coverage. By default, columns with more than 30% gaps or no weighted canonical residues have blank scores. The command writes scores to stdout unless you supply `--output`. Output parent directories must exist, and output files are overwritten.

Select `--method rvne-optimized` for batched RVNE. Add `--settings parameter_retuning/results/parameters.json` to use the AUROC-retuned parameters, or use `--settings benchmark/results/scaw_revision/parameters.json` to match the archived SCAW benchmark. Add `--settings-output settings.json` to save effective settings. See the [SCAW-RVNE guide](scaw_rvne/README.md) for segment export and parameter options.

### Published baselines

Run the published column baselines from `code/`.

```text
python -m baseline.cli baselines --input data/example/small_alignment.fasta --reference-baselines
```

This writes per-site TSV to stdout or to the file supplied with `--output`. The default score is normalized Shannon entropy. Add `--reference-baselines` to include negative KL divergence, negative Jensen-Shannon divergence, negative BLOSUM62 sum-of-pairs similarity and adjusted entropy. Higher values indicate greater variability. Use `--weights henikoff` for sequence weighting. Both nongap and canonical coverage are reported, with blank entries for unavailable scores.

## Reproduce evaluations

Run a small matched-constraint benchmark of the standalone baselines using the supplied implementation. It reports Spearman correlation, AUROC, sensitivity, specificity and matched-pair accuracy.

```text
python -m benchmark.run_benchmark --suite constraint --size 8 --length 60 --seed 7 --reference-baselines
```

To rerun the SCAW-RVNE parameter grid and held-out evaluation on the bundled synthetic MSAs, run the following command with a new output directory. The full search can take several minutes.

```text
python -m parameter_retuning.run --output retuning_check
```

Recompute the published baselines on the same 12 INDELible inputs used by the browser comparison with the following command.

```text
python -m benchmark.compare_scaw_baselines --results benchmark/results/scaw_revision --output baseline_summary_check.tsv
```

The [SCAW results report](benchmark/results/scaw_revision/README.md) describes the comparison cohorts.

Benchmark 2 uses curated M-CSA catalytic residues in real Pfam alignments. Run `python -m benchmark.real_world.replay_pilot` for the PF01177 pilot and `python -m benchmark.real_world.replay_followup` for the four-family evaluation. See the [real-world benchmark guide](benchmark/real_world/README.md) and [saved results](benchmark/results/real_world_v1/README.md).

## Test data

| Purpose | Input |
| --- | --- |
| AUROC parameter retuning | [`data/parameter_retuning/indelible_inputs.zip`](data/parameter_retuning/indelible_inputs.zip) contains 24 validation and 32 held-out synthetic MSAs. |
| Synthetic comparison across methods | [`data/benchmark/fresh_inputs.zip`](data/benchmark/fresh_inputs.zip) contains the 12 INDELible families shown in the browser. |
| Catalytic residue evaluation | [`data/real_world/mcsa_pfam/`](data/real_world/mcsa_pfam/) contains the inputs for five Pfam families, with alignment and coordinate provenance. |
| Quick test and real-data example | [`data/example/`](data/example/) contains the default CLI input and the UniProt globins, including their precomputed MAFFT and ClustalW alignments. |

See the [data guide](data/README.md) for file contents and scoring commands.

## Project structure

| Path | Purpose |
| --- | --- |
| [`scaw_rvne/`](scaw_rvne/README.md) | Batched RVNE and segment-constrained contextual scoring (SCAW-RVNE). |
| [`baseline/`](baseline/README.md) | Original RVNE, published variability scores, shared FASTA routines and the scoring CLI. |
| [`data/`](data/README.md) | Inputs for retuning, method comparison, assessor tests and the quick start, plus BLOSUM62 reference matrices. |
| [`benchmark/`](benchmark/README.md) | Evaluation, comparisons, ablations and archived benchmark outputs. |
| [`parameter_retuning/`](parameter_retuning/README.md) | AUROC-based parameter selection and frozen settings. |
| [`data_generation/`](data_generation/README.md) | INDELible alignments, site truth and benchmark input designs. |
| [`msa_alignment/`](msa_alignment/README.md) | MAFFT and ClustalW integration and a real-protein globin alignment comparison. |
| [`frontend/`](frontend/) | Local browser interface and Python server. |

To run one test suite, pass its test directory to unittest, for example `python -m unittest discover -s baseline/tests`.
