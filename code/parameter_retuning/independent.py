"""Tune column RVNE and SCAW-RVNE independently on one validation domain."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from baseline.msa import GAPS, read_fasta
from baseline.scoring_methods.rvne import DEFAULT_PARAMETERS, paper_parameter_grid, site_profiles
from benchmark.metrics import roc_auc
from benchmark.run_expansion import fingerprint
from benchmark.run_rvne_benchmark import write_tsv
from scaw_rvne import scaw
from scaw_rvne.rvne_optimized import score_grid
from .run import DATASET, load_splits


REAL_DATASET = DATASET.with_name("csa_validation.zip")


def load_real(path):
    with ZipFile(path) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        for row in manifest["cases"]:
            alignment = read_fasta(archive.read(row["alignment"]).decode("ascii").splitlines())
            labels = np.zeros(alignment.length, dtype=bool)
            labels[row["positive_columns_0based"]] = True
            reference = np.array([aa not in GAPS for aa in alignment.sequences[0]])
            yield row["id"], site_profiles(alignment), labels, reference


def case_aucs(case):
    name, sites, conserved, reference = case
    eligible = sites.valid & reference
    labels = conserved[eligible].tolist()
    if not any(labels) or all(labels):
        return name, None
    valid = sites.valid
    raw = np.full(valid.shape, np.nan)
    coverage = sites.coverage
    result = []
    for scores in score_grid(sites, paper_parameter_grid()):
        raw[valid] = scores
        column = scores[reference[valid]] * coverage[eligible]
        context = scaw.contextual_scores(raw, coverage, "scaw").scores[eligible]
        result.append([roc_auc(np.round(values, 12).tolist(), labels) for values in (column, context)])
    return name, np.array(result)


def ranks(means):
    grid = paper_parameter_grid()
    reference = tuple(asdict(DEFAULT_PARAMETERS).values())
    order = sorted(range(len(grid)), key=lambda i: (
        -round(float(means[i]), 12),
        sum(abs(value - default) for value, default in zip(asdict(grid[i]).values(), reference)),
        grid[i],
    ))
    return order


def tune(domain, dataset, output, workers):
    metadata = {"validation_seed_groups": [], "test_seed_groups": []}
    if domain == "synthetic":
        validation, test = load_splits(dataset)
        metadata.update(validation_seed_groups=sorted({family.seed // 100 for family in validation}),
                        test_seed_groups=sorted({family.seed // 100 for family in test}))
        cases = [(str(family.seed), family.sites, family.truth.conserved, family.sites.valid)
                 for family in validation]
    else:
        cases = list(load_real(dataset))

    print(f"Searching {len(cases)} {domain} validation MSAs", flush=True)
    eligible, rows = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for name, scores in pool.map(case_aucs, cases):
            if scores is not None:
                eligible.append(name)
                rows.append(scores)
            print(f"{name}: {'scored' if scores is not None else 'one class'}", flush=True)
    if not eligible:
        raise ValueError("no validation MSAs with two eligible site classes")

    grid = paper_parameter_grid()
    means = np.mean(rows, axis=0)
    metadata.update(eligible_validation_msas=len(eligible), validation_msas=len(cases),
                    eligible_case_ids=eligible, grid_size=len(grid))
    settings = dict(context_version=scaw.METHOD_VERSION, context=asdict(scaw.ContextParameters()),
                    selection_domain=domain, rvne_tuning=metadata,
                    objective="mean per-MSA AUROC at maximum 30% column gaps",
                    dataset=f"data/parameter_retuning/{dataset.name}", dataset_sha256=fingerprint(dataset),
                    runner_sha256=fingerprint(Path(__file__)))
    output.mkdir(parents=True, exist_ok=False)
    for j, method in enumerate(("column_rvne", "rvne")):
        order = ranks(means[:, j])
        settings[method] = asdict(grid[order[0]])
        metadata[f"{method}_validation_mean_auroc"] = float(means[order[0], j])
        write_tsv(output / f"{method}_grid.tsv", [
            {"rank": rank, **asdict(grid[i]), "mean_auroc": float(means[i, j]), "n": len(eligible)}
            for rank, i in enumerate(order, 1)])
    (output / "parameters.json").write_text(json.dumps(settings, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("domain", choices=("synthetic", "real"))
    parser.add_argument("--dataset", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    dataset = args.dataset or (DATASET if args.domain == "synthetic" else REAL_DATASET)
    tune(args.domain, dataset, args.output, args.workers)


if __name__ == "__main__":
    main()
