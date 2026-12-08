"""Select SCAW-RVNE parameters by AUROC and evaluate the held-out MSAs."""

import argparse
import csv
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import platform
from zipfile import BadZipFile, ZipFile

import numpy as np

from benchmark.metrics import roc_auc
from benchmark.run_rvne_benchmark import summarize, write_tsv
from benchmark.run_scaw_revision import METRICS, STUDY_SETTINGS, calibrate, evaluate
from benchmark.run_supplemental_benchmark import family_from_records
from benchmark.rvne_evaluation import site_metrics
from baseline.msa import read_fasta
from baseline.scoring_methods.rvne import DEFAULT_PARAMETERS, RVNEParameters, paper_parameter_grid
from scaw_rvne import scaw
from scaw_rvne.rvne_optimized import score_grid, score_optimized


DATASET = Path(__file__).resolve().parents[1] / "data" / "parameter_retuning" / "indelible_inputs.zip"


def load_splits(path):
    """Read FASTA and site truth directly from the archive's split manifest."""
    splits = {"validation": [], "test": []}
    seeds = set()
    with ZipFile(path) as archive:
        manifest = csv.DictReader(archive.read("manifest.tsv").decode("utf-8").splitlines(), delimiter="\t")
        for entry in manifest:
            split = entry["split"]
            seed = int(entry["seed"])
            if split not in splits or seed in seeds:
                raise ValueError(f"invalid split or repeated seed in the dataset: {split}, {seed}")
            seeds.add(seed)
            alignment = read_fasta(archive.read(entry["fasta"]).decode("ascii").splitlines())
            truth = csv.DictReader(archive.read(entry["truth"]).decode("ascii").splitlines(), delimiter="\t")
            splits[split].append(family_from_records(entry, alignment, list(truth)))
    if not all(splits.values()):
        raise ValueError("the dataset needs both validation and test MSAs")
    return splits["validation"], splits["test"]


def select_rvne_by_auc(validation):
    """Search the published RVNE grid using the final SCAW scores."""
    grid = paper_parameter_grid()
    sums = np.zeros(len(grid))
    eligible = 0
    for family in validation:
        valid = family.sites.valid
        labels = family.truth.conserved[valid].tolist()
        if not any(labels) or all(labels):
            continue
        eligible += 1
        coverage = family.sites.coverage
        raw = np.full(len(valid), np.nan)
        for i, scores in enumerate(score_grid(family.sites, grid)):
            raw[valid] = scores
            final = scaw.contextual_scores(raw, coverage, "scaw").scores
            sums[i] += roc_auc(np.round(final[valid], 12).tolist(), labels)
    if not eligible:
        raise ValueError("AUROC selection requires a validation MSA with both conserved and variable sites")
    means = sums / eligible
    reference = tuple(asdict(DEFAULT_PARAMETERS).values())
    order = sorted(range(len(grid)), key=lambda i: (
        -round(float(means[i]), 12),
        sum(abs(value - default) for value, default in zip(asdict(grid[i]).values(), reference)),
        grid[i],
    ))
    rows = [{"rank": rank, **asdict(grid[i]), "mean_auroc": float(means[i]), "n": eligible}
            for rank, i in enumerate(order, 1)]
    return grid[order[0]], rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, default=DATASET, help="ZIP containing a split manifest and input MSAs")
    parser.add_argument("--output", type=Path, required=True, help="new output directory")
    args = parser.parse_args()
    try:
        validation, held_out = load_splits(args.dataset)
        archived = json.loads(STUDY_SETTINGS.read_text(encoding="utf-8"))
        historical = RVNEParameters(**archived["rvne"])
        args.output.mkdir(parents=True, exist_ok=False)
        print(f"Searching the RVNE grid on {len(validation)} validation MSAs...", flush=True)
        selected, grid = select_rvne_by_auc(validation)
    except (BadZipFile, OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"error: {exc}\n")

    thresholds, sensitivity = calibrate(validation, selected)
    settings = {
        "context_version": scaw.METHOD_VERSION,
        "rvne": asdict(selected),
        "context": asdict(scaw.ContextParameters()),
        "thresholds": thresholds,
        "default_selection": "c=1, radius=3, center=0.5 fixed before test evaluation",
        "rvne_source": "Highest mean per-MSA ROC AUC of SCAW scores on the RVNE paper grid",
        "rvne_tuning": {
            "validation_seed_groups": sorted({family.seed // 100 for family in validation}),
            "test_seed_groups": sorted({family.seed // 100 for family in held_out}),
            "eligible_validation_msas": grid[0]["n"],
            "grid_size": len(grid),
            "validation_mean_auroc": grid[0]["mean_auroc"],
        },
        "threshold_source": f"{len(validation)} validation MSAs; calibrated per method",
        "dataset_sha256": hashlib.sha256(args.dataset.read_bytes()).hexdigest(),
        "implementation_sha256": hashlib.sha256(Path(scaw.__file__).read_bytes()).hexdigest(),
        "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "python": platform.python_version(),
        "numpy": np.__version__,
    }
    (args.output / "parameters.json").write_text(json.dumps(settings, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    write_tsv(args.output / "rvne_grid.tsv", grid)
    write_tsv(args.output / "validation_sensitivity.tsv", sensitivity)

    rows, provenance = evaluate(held_out, "indelible_core", selected, thresholds)
    comparison = [{**row, "method": "selected"} for row in rows if row["method"] == "v2"]
    for name, parameters in (("historical", historical), ("paper_default", DEFAULT_PARAMETERS)):
        for family in held_out:
            raw = score_optimized(family.sites, parameters)
            scores = scaw.contextual_scores(raw, family.sites.coverage, "scaw").scores
            comparison.append({"method": name, "scenario": family.scenario,
                               **site_metrics(scores, family.truth.truth, family.truth.conserved, 0.)})
    write_tsv(args.output / "families.tsv", rows)
    write_tsv(args.output / "inputs.tsv", provenance)
    write_tsv(args.output / "summary.tsv", summarize(rows, METRICS))
    write_tsv(args.output / "rvne_comparison.tsv", summarize(comparison, ("auroc", "auprc", "spearman")))
    print(f"Evaluated {len(held_out)} test MSAs. Results written to {args.output}.")


if __name__ == "__main__":
    main()
