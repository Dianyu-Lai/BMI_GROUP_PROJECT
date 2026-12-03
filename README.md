# BMI3 Protein Conservation Scoring

BMI3 Algorithms ICA Group 1 implements relative von Neumann entropy (RVNE), an exact batched version, and segment-constrained contextual scoring (SCAW-RVNE) for protein multiple sequence alignments. The project includes published baselines, synthetic data with known site labels, and a browser interface.

## Dependencies

Use **Python 3.10+** and **NumPy >=1.26,<3**. Install NumPy with:

```text
python -m pip install "numpy>=1.26,<3"
```

RVNE and the browser require NumPy. The standalone baselines use the Python standard library. Synthetic generation additionally requires **INDELible 1.03** ([setup](code/data_generation/README.md#install-and-configure)). Aligning unaligned proteins requires **MAFFT 7** or **ClustalW 2.1** on `PATH`; the browser also accepts executable paths through `BMI3_MAFFT` or `BMI3_CLUSTALW`.

## Browser demo

From the repository root:

```text
python code/frontend/server.py
```

Open [http://127.0.0.1:8765/](http://127.0.0.1:8765/). Use `--port 8766` to select another port.

- **Analyze:** select a bundled example or upload aligned FASTA, choose RVNE or SCAW-RVNE, then click **Score alignment**. Unaligned FASTA can be aligned with an installed MAFFT or ClustalW executable.
- **Generate MSA:** generate a synthetic alignment with INDELible, download its FASTA and site-truth TSV, or select **Use this MSA** to analyze it.
- **Benchmarks:** view supplied method comparisons, ablations, timings and globin profiles offline.

Results include downloadable site scores, effective settings and SCAW segments. The demo accepts up to 500 sequences, 2,000 aligned columns and a 1 MiB FASTA. Downloads expire after 30 minutes or when the server restarts.

## Command-line scoring

The following commands run from `code/` in PowerShell, CMD or a Unix shell. No `PYTHONPATH` setting is needed.

```text
cd code
python -m rvne.src.msa_conservation.cli score --input rvne/data/examples/small_alignment.fasta --method rvne
```

The input is an aligned protein FASTA. Site and segment coordinates are one-based and inclusive. Higher RVNE and SCAW scores indicate stronger conservation. The final score includes nongap coverage. By default, columns with more than 30% gaps or no weighted canonical residues have blank scores. The command writes scores to stdout unless you supply `--output`. Output parent directories must exist, and output files are overwritten.

Select `--method rvne-optimized` for batched RVNE or `--method scaw-rvne` for SCAW-RVNE. Add `--settings benchmark/results/scaw_revision/parameters.json` to use the study parameters or `--settings-output settings.json` to save effective settings. See the [improved scoring guide](code/scaw_rvne/README.md) for segment export and SCAW parameters.

### Published baselines

From `code/`:

```text
python -m baseline.src.msa_conservation.cli rvne/data/examples/small_alignment.fasta --reference-baselines
```

This writes per-site TSV to stdout. The default score is normalized Shannon entropy; `--reference-baselines` adds negative KL divergence, negative Jensen-Shannon divergence, negative BLOSUM62 sum-of-pairs similarity and adjusted entropy. Higher values indicate greater variability. Use `--weights henikoff` for sequence weighting. Both nongap and canonical coverage are reported; unavailable scores are blank.

## Project structure and results

| Path | Purpose |
| --- | --- |
| [`code/rvne/`](code/rvne/README.md) | Original RVNE, shared FASTA routines, the scoring CLI and a bundled aligned example. |
| [`code/scaw_rvne/`](code/scaw_rvne/README.md) | Batched RVNE and segment-constrained contextual scoring (SCAW-RVNE). |
| [`code/baseline/`](code/baseline/) | Published column-based variability scores. |
| [`code/benchmark/`](code/benchmark/README.md) | Evaluation, parameter selection, comparisons, ablations and archived benchmark outputs. |
| [`code/data_generation/`](code/data_generation/README.md) | INDELible alignments, site truth and benchmark input designs. |
| [`code/msa_alignment/`](code/msa_alignment/README.md) | MAFFT and ClustalW integration and a real-protein globin alignment comparison. |
| [`code/frontend/`](code/frontend/) | Local browser interface and Python server. |

The [SCAW results report](code/benchmark/results/scaw_revision/README.md) summarizes the supplied comparisons and explains their data cohorts. The browser comparison uses 12 INDELible families.

From `code/`, run `python -m benchmark.run_benchmark --size 8 --length 60 --reference-baselines` for a small baseline comparison. Run `python -m unittest discover -s rvne/tests` for the original scorer tests. The `scaw_rvne`, `benchmark`, `data_generation`, `msa_alignment` and `frontend` directories each have a `tests` directory for the same command.
