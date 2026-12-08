"""Measure AUROC and average precision across the real-only RVNE parameter grid."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import asdict
import json
from pathlib import Path

import numpy as np

from baseline.scoring_methods.rvne import paper_parameter_grid, site_profiles
from benchmark.metrics import roc_auc
from benchmark.real_world.acquire import DATA as PFAM_DATA
from benchmark.real_world.replay_followup import load_verified_families, read_partition
from benchmark.run_expansion import fingerprint
from benchmark.run_rvne_benchmark import write_tsv
from benchmark.rvne_evaluation import average_precision
from scaw_rvne.rvne_optimized import score_grid
from scaw_rvne.scaw import ContextParameters, METHOD_VERSION, contextual_scores
from .independent import REAL_DATASET, load_real, ranks


METHODS = ("RVNE", "SCAW-RVNE")
METRICS = ("auroc", "auprc")
OUTPUT = Path(__file__).resolve().parents[1] / "benchmark" / "results" / "real_parameter_grid"


def case_metrics(case):
    name, sites, conserved, reference = case
    eligible = sites.valid & reference
    labels = conserved[eligible]
    label_list = labels.tolist()
    if not labels.any() or labels.all():
        raise ValueError(f"validation alignment {name} needs both site classes")

    valid = sites.valid
    raw = np.full(valid.shape, np.nan)
    coverage = sites.coverage
    selected = reference[valid]
    result = []
    for scores in score_grid(sites, paper_parameter_grid()):
        raw[valid] = scores
        column = scores[selected] * coverage[eligible]
        context = contextual_scores(raw, coverage, "scaw").scores[eligible]
        pair = []
        for profile in (column, context):
            values = np.round(profile, 12)
            pair.append((roc_auc(values.tolist(), label_list), average_precision(values, labels)))
        result.append(pair)
    return name, np.array(result)


def run(dataset, output, workers, *, pfam_root=None):
    if pfam_root is None:
        cases = list(load_real(dataset))
    else:
        calibration, _ = read_partition(pfam_root, dataset)
        cases = [(case.metadata["instance_id"], site_profiles(case.alignment), case.labels, case.reference)
                 for case in load_verified_families(pfam_root, calibration)]
    if not cases:
        raise ValueError("validation archive has no alignments")
    if output.exists():
        raise FileExistsError(f"output directory already exists: {output}")

    print(f"Scoring {len(cases)} real validation MSAs", flush=True)
    ids, measurements = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for name, values in pool.map(case_metrics, cases):
            ids.append(name)
            measurements.append(values)
            print(name, flush=True)
    scores = np.mean(measurements, axis=0)

    output.mkdir(parents=True)
    rows = []
    for m, method in enumerate(METHODS):
        positions = []
        for k in range(len(METRICS)):
            order = ranks(scores[:, m, k])
            ranked = np.empty(len(order), dtype=int)
            ranked[order] = np.arange(1, len(order) + 1)
            positions.append(ranked)
        for i, parameters in enumerate(paper_parameter_grid()):
            row = dict(method=method, **asdict(parameters), n=len(ids))
            for k, metric in enumerate(METRICS):
                row[f"mean_{metric}"] = float(scores[i, m, k])
                row[f"rank_{metric}"] = int(positions[k][i])
            rows.append(row)
    write_tsv(output / "grid.tsv", rows)
    manifest = dict(dataset=dataset.name, dataset_sha256=fingerprint(dataset), validation_ids=ids,
                    context=asdict(ContextParameters()), maximum_gap=.3, score_rounding_places=12,
                    aggregation="unweighted mean of MSA-level metrics",
                    runner_sha256=fingerprint(Path(__file__)))
    if pfam_root is not None:
        manifest.update(dataset_type="mcsa_pfam_partition", validation_families=sorted(calibration))
    (output / "run.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {len(rows)} method and parameter combinations to {output}")


def freeze_parameters(output, metric):
    """Save each method's calibration winner for an explicitly chosen metric."""
    manifest = json.loads((output / "run.json").read_text(encoding="utf-8"))
    grid = output / "grid.tsv"
    with grid.open(encoding="utf-8", newline="") as handle:
        winners = {row["method"]: row for row in csv.DictReader(handle, delimiter="\t")
                   if row[f"rank_{metric}"] == "1"}
    if set(winners) != set(METHODS):
        raise ValueError("expected a calibration winner for each method")
    rvne, scaw = ({key: float(winners[method][key]) for key in ("r", "s1", "s2")} for method in METHODS)
    settings = dict(
        context_version=METHOD_VERSION, rvne=scaw, column_rvne=rvne, context=manifest["context"],
        rvne_tuning=dict(selection_criterion=f"mean_{metric}", dataset_sha256=manifest["dataset_sha256"],
                         calibration_grid_sha256=fingerprint(grid), validation_seed_groups=[], test_seed_groups=[],
                         validation_families=manifest.get("validation_families", []),
                         validation_ids=manifest["validation_ids"],
                         calibration_scores={method: {m: float(row[f"mean_{m}"]) for m in METRICS}
                                             for method, row in winners.items()}),
    )
    path = output / f"parameters_by_{metric}.json"
    with path.open("x", encoding="utf-8") as handle:
        handle.write(json.dumps(settings, indent=2) + "\n")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--dataset", type=Path, default=REAL_DATASET)
    source.add_argument("--pfam-split", type=Path, help="use only the calibration families in this partition")
    parser.add_argument("--pfam-root", type=Path, default=PFAM_DATA)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--freeze-by", choices=METRICS, action="append", default=[],
                        help="save a separate frozen parameter file per calibration metric")
    args = parser.parse_args()
    run(args.pfam_split or args.dataset, args.output, args.workers,
        pfam_root=args.pfam_root if args.pfam_split else None)
    for metric in dict.fromkeys(args.freeze_by):
        freeze_parameters(args.output, metric)


if __name__ == "__main__":
    main()
