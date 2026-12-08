# BMI3 Protein Conservation Scoring

BMI3 Algorithms ICA Group 1 implements relative von Neumann entropy (RVNE) with segment-constrained adaptive windowing (SCAW-RVNE) for protein multiple sequence alignments (MSAs). The project includes published baselines, synthetic data with known site labels, and a browser interface.

## Quick start

Extract `GROUP1.zip`, open a terminal in the directory containing `run_scaw_rvne.py`, and run the following commands. Use Python 3.10 or newer.

```text
python -m pip install "numpy>=1.26,<3"
python run_scaw_rvne.py
```

The scoring command prints a per-site TSV for the bundled example using SCAW-RVNE. Run `python -B run_tests.py` for the bundled-example smoke test and the gap-threshold settings regression test.

To launch the browser demo, run `python run_server.py` and open [http://127.0.0.1:8765/](http://127.0.0.1:8765/).

## Dependencies

Use **Python 3.10+** and **NumPy >=1.26,<3** for RVNE, SCAW-RVNE and the browser. The standalone baselines use the Python standard library. The following executables are optional for the quick start.

- To generate new synthetic MSAs, install **INDELible 1.03** using the [generation setup](data_generation/README.md#install-and-configure).
- **Unaligned protein FASTA** requires a separate installation of **MAFFT 7** or **ClustalW 2.1**. The project calls the selected executable and cannot align the input if that executable is unavailable. Scoring an existing MSA, including the bundled aligned examples, works with Python and NumPy.
- Put the installed aligner on `PATH` or pass its full path. The browser server reads `BMI3_MAFFT` and `BMI3_CLUSTALW`. The `msa_alignment.real_data` command takes `--mafft-exe` and `--clustalw-exe`. A comparison using `--aligner both` requires both executables.

For the browser on Windows, set the variable for the aligner you installed in the same PowerShell window before starting the server. Replace the example paths with your installation paths.

```powershell
$env:BMI3_MAFFT = 'C:\Tools\mafft-win\mafft.bat'
$env:BMI3_CLUSTALW = 'C:\Tools\ClustalW2\clustalw2.exe'
python run_server.py
```

See the [alignment guide](msa_alignment/README.md) for downloads and command-line examples.

## Browser demo

Run `python run_server.py --port 8766` to use a different port.

- In **Analyze**, select a bundled example or upload an aligned FASTA, choose RVNE or SCAW-RVNE, then click **Score alignment**. Choose **UniProt globins · MAFFT aligned** to test real protein sequences without installing an aligner.
- In **Generate MSA**, generate a synthetic alignment with INDELible. Download its FASTA and site-truth TSV or select **Use this MSA** to analyze it.
- In **Benchmarks**, view the archived method comparisons, ablations, timings and globin score comparison offline. The globin score comparison is also available as a [bundled TSV](msa_alignment/results/reference_scores.tsv).

The example selector includes five synthetic examples from `data/benchmark1/fresh_inputs.zip`, the small practice alignment and two globin inputs.

Results include downloadable site scores, effective settings and SCAW segments. The demo accepts up to 500 sequences, 2,000 aligned columns and a 1 MiB FASTA. Downloads expire after 30 minutes or when the server restarts.

## Command-line scoring

Run the following commands from the GROUP1 folder in PowerShell, CMD or a Unix shell.

```text
python run_scaw_rvne.py --input data/example/small_alignment.fasta --output scores.tsv --segments-output segments.tsv
python run_scaw_rvne.py --input data/example/small_alignment.fasta --method rvne
```

The input is an aligned protein FASTA. Site and segment coordinates are one-based and inclusive. Higher RVNE and SCAW scores indicate stronger conservation. The final score includes nongap coverage. By default, columns with more than 30% gaps or no weighted canonical residues have blank scores. The command writes scores to stdout unless you supply `--output`. Output parent directories must exist, and output files are overwritten.

Select `--method rvne-optimized` for batched RVNE. Add `--settings parameter_tuning/results/parameters.json` to use the AUROC-retuned parameters, or follow the [frozen-settings example](scaw_rvne/README.md) for the archived SCAW benchmark. Add `--settings-output settings.json` to save effective settings. When scoring the same input with the same method, `--settings settings.json` restores the RVNE parameters, SCAW context and maximum gap fraction. An explicit `--max-gap` overrides the saved value. See the [SCAW-RVNE guide](scaw_rvne/README.md) for the segment export options.

### Published baselines

Run the published column baselines from the GROUP1 folder.

```text
python -m baseline.cli baselines --input data/example/small_alignment.fasta --reference-baselines
```

This writes per-site TSV to stdout or to the file supplied with `--output`. The default score is normalized Shannon entropy. Add `--reference-baselines` to include negative KL divergence, negative Jensen-Shannon divergence, negative BLOSUM62 sum-of-pairs similarity and adjusted entropy. Higher values indicate greater variability. Use `--weights henikoff` for sequence weighting. Both nongap and canonical coverage are reported, with blank entries for unavailable scores.

## Project workflow

Run all commands from `GROUP1/`. The research workflow is data preparation, validation-set parameter selection, frozen-parameter evaluation, then plotting saved tables. Scoring an individual MSA and using the browser are separate entry points and do not require rerunning the research experiments.

| Stage | Input and code | Output |
| --- | --- | --- |
| 1. Prepare inputs | Use bundled `data/` inputs. For new synthetic inputs, use `data_generation/` or `benchmark.code.benchmark1.run_expansion generate`; for unaligned proteins, use `msa_alignment/`. | Aligned FASTA, synthetic site-truth tables or real residue annotations, and split manifests. |
| 2. Select parameters | `parameter_tuning.run` searches 1,331 settings on the synthetic validation split using mean per-MSA AUROC of final SCAW scores. | Frozen `parameters.json`, validation grid and held-out evaluation tables in a new output directory. |
| 3. Run Benchmark 1 | `benchmark.code.benchmark1.run_expansion` reads `data/benchmark1/scaw_expansion_v1/manifest.tsv` and frozen parameters. Its separate validation families calibrate classification thresholds. | Test metrics, family means, paired comparisons and A-D ablations for main, motif, indel and mutation suites. |
| 4. Run Benchmark 2 | `benchmark.code.benchmark2.replay` reads the four verified full-MSA Pfam families and M-CSA labels. Add `--pilot` to evaluate PF01177 separately. | Real catalytic-site ranking metrics and coverage tables. No parameter fitting occurs in these replays. |
| 5. Plot results | `benchmark/result/plot.R` reads saved TSVs, including tables inside `raw_results.zip`. R is required only for plotting. | Figures under `benchmark/result/figures/benchmark1/` and `benchmark2/`. The short-motif supplement is stored with Benchmark 2 figures but uses synthetic inputs. |
| 6. Demonstrate the tool | `run_scaw_rvne.py` scores an MSA; `run_server.py` starts the browser interface. | Site scores, optional segment/settings exports, and interactive alignment views. |

### Parameters used by each entry point

| Entry point | Parameter source |
| --- | --- |
| `python run_scaw_rvne.py` without `--settings` | Published RVNE base parameters `(0.8, 0.8, 0.8)`, with SCAW context enabled by the default method. |
| Main benchmark defaults | `parameter_tuning/results/parameters.json`: `(0.1, 0.5, 0.4)`, selected using synthetic validation AUROC. Supply this file explicitly when scoring an MSA with the same settings. |
| Browser Frozen setting and archived SCAW study | `scaw_revision/parameters.json` inside `benchmark/result/raw_results.zip`. These are archived study settings; the browser does not automatically switch to a newly tuned file. |
| Optional independent-domain experiment | `parameter_tuning.independent synthetic` or `real` selects separate column-RVNE and SCAW parameters. See the [retuning guide](parameter_tuning/README.md#independent-tuning-by-data-domain). These runs are separate from the shared-parameter comparison. |

In the independent experiment's JSON, `column_rvne` contains the column-only optimum and `rvne` contains the SCAW optimum. The scoring CLI reads `rvne` from a settings file even when `--method rvne` is selected; use explicit `--r`, `--s1` and `--s2` overrides to score the independently tuned column method.

### Reproduce the main workflow

Existing frozen settings can be reused. Only rerun the search when reproducing parameter selection, using a new destination:

```text
python -m parameter_tuning.run --output parameter_tuning/local_run
```

The following evaluation commands use the bundled frozen settings and write new tables under `benchmark/runs/`. Use fresh output paths for each run. To evaluate newly selected settings instead, replace each `--parameters` path with the new run's `parameters.json`.

```text
python -m benchmark.code.benchmark1.run_expansion --parameters parameter_tuning/results/parameters.json --output benchmark/runs/benchmark1
python -m benchmark.code.benchmark2.replay --parameters parameter_tuning/results/parameters.json --output benchmark/runs/benchmark2/verified_followup
python -m benchmark.code.benchmark2.replay --pilot --parameters parameter_tuning/results/parameters.json --output benchmark/runs/benchmark2/pilot_pf01177
```

The expansion runner reads the unpacked inputs in `data/benchmark1/scaw_expansion_v1/`. Its optional `generate` command requires INDELible and writes new inputs to `benchmark/runs/scaw_expansion_v1_inputs/` by default. Pass the new manifest with `--manifest` to evaluate that dataset. Retuning and the archived fresh-input comparison read their ZIPs directly.

For the browser's archived 12-family comparison, recompute the classical baselines separately:

```text
python -m benchmark.code.benchmark1.run_benchmark archive --inputs data/benchmark1/fresh_inputs.zip --output baseline_summary_check.tsv
```

This comparison uses a separate cohort from the family-paired expansion benchmark. Additional historical runners are described in the [benchmark guide](benchmark/README.md).

### Keep inputs, results and plotting separate

| Location | Role |
| --- | --- |
| `data/` | Evaluation inputs, examples and reference matrices. The expansion and real-world inputs currently also include unpacked directories. |
| `parameter_tuning/results/parameters.json` | Bundled frozen parameters. `raw_parameter_performance.zip` in the same directory stores the original tuning tables. |
| `benchmark/runs/` | New evaluation outputs. Runners do not automatically update the bundled result archive or figures. |
| `benchmark/result/raw_results.zip` | Archived raw tables, settings and historical reports, preserving their original run names. |
| `benchmark/result/plot.R` | Shared plotting code. Reads saved metrics without rerunning scoring or tuning. |
| `benchmark/result/figures/benchmark1/`, `benchmark2/` | Presentation figures. Existing images can represent different archived experiments and parameter choices. |

See the [results index](benchmark/result/README.md) and [plotting commands](benchmark/README.md#plot-saved-results). Catalytic-site and short-motif panels use different test sets. Select the matching result table and parameter provenance before comparing or redrawing figures.

## Test data

| Purpose | Input |
| --- | --- |
| AUROC parameter retuning | [`data/parameter_tuning/benchmark1.zip`](data/parameter_tuning/benchmark1.zip) contains 24 validation and 32 held-out synthetic MSAs. |
| Optional real-domain retuning | [`data/parameter_tuning/benchmark2.zip`](data/parameter_tuning/benchmark2.zip) contains the screened CSA/HSSP validation subset. |
| Synthetic comparison across methods | [`data/benchmark1/fresh_inputs.zip`](data/benchmark1/fresh_inputs.zip) contains the 12 INDELible families behind the archived browser comparison. |
| Family-paired synthetic evaluation | `data/benchmark1/scaw_expansion_v1/manifest.tsv` links separate validation and test families for the main, motif, indel and mutation suites. |
| Catalytic residue evaluation | [`data/benchmark2/mcsa_pfam/`](data/benchmark2/mcsa_pfam/) contains inputs for the four-family full-alignment comparison, the PF01177 seed pilot and the expanded cohorts. |
| Quick test and real-data example | [`data/example/`](data/example/) contains the default CLI input and the UniProt globins, including their precomputed MAFFT and ClustalW alignments. |

See the [data guide](data/README.md) for file contents and scoring commands.

## Project structure

| Path | Purpose |
| --- | --- |
| [`scaw_rvne/`](scaw_rvne/README.md) | Batched RVNE and segment-constrained contextual scoring (SCAW-RVNE). |
| [`baseline/`](baseline/README.md) | Original RVNE, published variability scores, shared FASTA routines and the scoring CLI. |
| [`data/`](data/README.md) | Inputs for retuning, method comparison, assessor tests and the quick start, plus BLOSUM62 reference matrices. |
| [`benchmark/`](benchmark/README.md) | Evaluation, comparisons, ablations and archived benchmark outputs. |
| [`parameter_tuning/`](parameter_tuning/README.md) | AUROC-based parameter selection and frozen settings. |
| [`data_generation/`](data_generation/README.md) | INDELible alignments, site truth and benchmark input designs. |
| [`msa_alignment/`](msa_alignment/README.md) | MAFFT and ClustalW integration and a real-protein globin alignment comparison. |
| [`frontend/`](frontend/) | Local browser interface and Python server. |

