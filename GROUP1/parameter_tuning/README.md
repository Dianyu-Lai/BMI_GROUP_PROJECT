# SCAW-RVNE parameter retuning

## Independent tuning by data domain

The domain retuning experiment (`domain_retuning/` in the [raw results ZIP](../benchmark/result/raw_results.zip))
selects separate RVNE and SCAW-RVNE settings on each of two validation datasets
and reruns the original synthetic and real benchmarks under both settings.
The synthetic search uses the existing INDELible validation split. The real
search reads the [screened CSA/HSSP subset](../data/parameter_tuning/benchmark2.zip),
whose manifest records the PDB reference, alignment columns, sampling seed,
and source checksums. See the experiment report for the reference overlap screen.

Run from the GROUP1 folder using fresh output paths. To rebuild the screened
subset from the [Capra and Singh archive](https://compbio.cs.princeton.edu/conservation/),
create `local_runs/` and run:

```text
python -m parameter_tuning.prepare_csa /path/to/conservation_data.tar.gz --test-data data/benchmark2/mcsa_pfam --output local_runs/csa_validation.zip
```

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
foreach ($domain in 'synthetic', 'real') {
    $out = "local_runs/$domain"
    $parameters = "$out/parameters/parameters.json"
    $dataset = if ($domain -eq 'synthetic') { 'data/parameter_tuning/benchmark1.zip' } else { 'data/parameter_tuning/benchmark2.zip' }
    python -m parameter_tuning.independent $domain --dataset $dataset --output "$out/parameters"
    python -m benchmark.code.benchmark1.run_expansion --parameters $parameters --output "$out/benchmark1"
    python -m benchmark.code.benchmark2.replay --parameters $parameters --output "$out/benchmark2/verified_followup"
    python -m benchmark.code.benchmark2.replay --pilot --parameters $parameters --output "$out/benchmark2/pilot_pf01177"
}
```

The output `column_rvne` stores the independently selected column-wise setting.
`rvne` stores the SCAW-RVNE setting used by all four SCAW variants. The `run`
module below reproduces the original shared-parameter experiment.

The real-only parameter grid (`real_parameter_grid/` in the [raw results ZIP](../benchmark/result/raw_results.zip))
compares the two methods across all parameter settings using both AUROC and AUPRC.
The matched Pfam split
uses the same M-CSA labels and Pfam full-MSA pipeline for calibration and test,
with each reference protein and Pfam clan assigned to a single side.
The expanded Pfam scan
adds two independent reference proteins to each side of that split.

## Run the workflow

Run the following command from the GROUP1 folder with Python 3.10+ and NumPy. The
bundled alignment and truth files make the run independent of an installed
INDELible executable.

```text
python -m parameter_tuning.run --output parameter_tuning/local_run
```

Use a new output directory for each run. The full search scores 1,331
parameter settings and can take several minutes.

1. Load the fixed validation and test splits from [`data/parameter_tuning/benchmark1.zip`](../data/parameter_tuning/benchmark1.zip).
2. Evaluate the grid from [Johansson and Toh (2010)](https://doi.org/10.1142/S021972001000494X)
   on the validation split. Search `r` and `s1` from 0 to 1 in steps of 0.1.
   Search `s2` from 0 to 0.9 in steps of 0.1 and include 0.99 as its final point.
3. Fix the SCAW window radius at 3, the center weight at 0.5 and the
   segmentation penalty multiplier at 1. Compute the final SCAW scores for
   every candidate. Calculate ROC AUC per MSA on scorable columns and average
   the results across MSAs that contain both site classes. Break ties at
   12 decimal places by distance to the published `(0.8, 0.8, 0.8)` settings.
4. Freeze the winning parameters and calibrate binary thresholds by maximizing
   balanced accuracy on the validation split. Evaluate the frozen settings on
   the held-out split. Report AUROC, AUPRC and Spearman for the winner, the
   archived project setting and the original RVNE setting, all using SCAW.

## Input data and results

The archive contains `manifest.tsv` and a matching FASTA and site-truth
TSV for each synthetic MSA. Each family has 50 sequences and 240 ancestral
sites. The aligned length can vary when indels are present. The truth TSV
records relative site rates, conservation targets, binary labels and segment
boundaries. Sites with a simulated relative rate at or below 0.18 are labeled
conserved. The seed for a family is the seed group times 100 plus the index of
its scenario in `data_generation.rvne_simulation.SCENARIOS`.

| Split | Seed groups | MSAs | MSAs with both classes |
| --- | --- | ---: | ---: |
| Validation | 201–203 | 24 | 18 |
| Held-out test | 401–404 | 32 | 24 |

The winning `(r, s1, s2)` is `(0.1, 0.5, 0.4)`. Its validation mean
AUROC is 0.978554 and its held-out mean AUROC is 0.979296.

| Saved file | Contents |
| --- | --- |
| [`parameters.json`](results/parameters.json) | Frozen parameters and decision thresholds with split and run provenance |
| [`raw_parameter_performance.zip`](results/raw_parameter_performance.zip) | Archived tuning tables, including `rvne_grid.tsv` (all 1,331 settings) and `rvne_comparison.tsv` (held-out comparisons) |

Each run also exports per-family ablation metrics, input fingerprints,
overall and per-scenario summaries, and the validation penalty-sensitivity table.

Use the frozen settings when scoring another alignment.

```text
python -m baseline.cli score --input my_alignment.fasta --method scaw-rvne --settings parameter_tuning/results/parameters.json
```
