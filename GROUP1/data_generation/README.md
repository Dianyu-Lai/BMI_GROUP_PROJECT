# Synthetic protein alignments

INDELible 1.03 generates protein alignments under WAG, JTT or LG, including evolutionary insertions and deletions. Each family includes per-column truth for evaluating conservation scores.

## Install and configure

Install the [Python dependencies](../README.md#dependencies) and [INDELible 1.03](https://docs.rc.ufl.edu/software/apps/indelible/). Place the executable on `PATH` or in `.tools/indelible/` next to the extracted `GROUP1/` folder. For another location, set its path in the current terminal.

| Shell | Executable path |
| --- | --- |
| PowerShell | `$env:INDELIBLE_BIN = "C:\tools\INDELible\indelible.exe"` |
| CMD | `set "INDELIBLE_BIN=C:\tools\INDELible\indelible.exe"` |
| Unix shell | `export INDELIBLE_BIN=/path/to/indelible` |

The CLI option `--indelible-bin` overrides the environment setting. Run the commands below from the `GROUP1/` folder.

## Generate an alignment

```text
python -m data_generation --scenario three-rate-blocks --size 20 --length 120 --seed 42 --insertion-rate 0.05 --deletion-rate 0.05 --output-dir data_generation/datasets/example_42
```

The output directory must be new. It contains `alignment.fasta`, `ground_truth.tsv`, `unaligned.fasta`, `metadata.json` and raw simulator outputs. Upload `alignment.fasta` in the [browser demo](../README.md#browser-demo) to score it.

Defaults are 50 sequences, 240 ancestral sites, divergence 0.7, seed 1, WAG and zero insertion/deletion rates. Indels can change the final alignment length. The `indels` scenario targets 20% gap occupancy when both event rates are zero. Use `--help` for available scenarios and options.

Truth positions are one-based alignment coordinates, including inserted columns. Each column inherits its region's relative rate; the continuous target is `exp(-effective_divergence × rate)`, and `conserved` is 1 for rates at or below 0.18. The TSV also records rate boundaries and observed gap fractions.

Settings can be supplied with `--config settings.json`; command-line options override JSON values. JSON paths are relative to the configuration file. For custom regions, `--regions regions.json` accepts a file containing an array of objects with `length` and `rate`, plus optional engine settings. It is mutually exclusive with `--scenario` and `--suite`.

## Output locations

| How you generate data | Where the output goes |
| --- | --- |
| CLI with `--output-dir` | The specified directory keeps the FASTA, site truth, metadata, and raw simulator files. A relative path is resolved from the current directory. |
| CLI with `--output` and `--truth` | The FASTA and truth go to those paths. Raw files go to `--work-dir` or to a sibling directory such as `sample.run` for `sample.fasta`. |
| Browser demo | The simulator uses a system temporary directory and removes it when the job ends. FASTA and truth remain downloadable from server memory for up to 30 minutes, subject to the server's job limit and restart. Use the download buttons to save them permanently. |
| Python `simulate()` | With `work_dir`, simulator files persist there. Without it, the temporary files are removed and the function returns the generated alignment and truth in memory. |

## Supplemental datasets

| Suite | Patterns | Default families |
| --- | --- | ---: |
| `abc` | A: uniform conservation; B: central variable block; C: short conserved motif | 36 |
| `d` | Low-medium-high-medium-low rate regions | 12 |
| `d-gaps` | Pattern D with rate-specific gap occupancy targets | 12 |

For example:

```text
python -m data_generation --suite abc --output-dir data_generation/datasets/indelible_abc
```

Suites default to 50 sequences, 240 ancestral sites and four replicates per setting. Each writes a `manifest.tsv` linking its FASTA, truth and metadata. Pattern A has a single class, so binary AUROC and AUPRC are undefined. The D gap targets are 3%, 12% and 25% for low-, medium- and high-rate regions; actual occupancy varies with the simulation.

[INDELible reference: Fletcher and Yang (2009)](https://doi.org/10.1093/molbev/msp098).
