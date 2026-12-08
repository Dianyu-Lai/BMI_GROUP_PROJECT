"""Compare frozen RVNE and SCAW methods on a split benchmark manifest."""

import argparse
from collections import defaultdict
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import platform

import numpy as np

from baseline.msa import GAPS, read_fasta
from baseline.scoring_methods.rvne import DEFAULT_PARAMETERS, RVNEParameters
from data_generation.rvne_simulation import D_RATES
from scaw_rvne.rvne_optimized import score_optimized
from scaw_rvne.scaw import METHOD_VERSION, WINDOW_RADIUS, context_from_settings, contextual_scores
from .generate_expansion import DEFAULT_INPUTS, GAP_REGIMES, ROOT, SUITES, VERSION
from .metrics import roc_auc, select_threshold
from .paired_statistics import BOOTSTRAP_SAMPLES, BOOTSTRAP_SEED, TIE_TOLERANCE, paired_rows, summarize_families
from .run_rvne_benchmark import write_tsv
from .run_supplemental_benchmark import family_from_records, read_tsv
from .rvne_evaluation import correlations, region_iou, site_metrics


DEFAULT_SETTINGS = ROOT / "parameter_retuning" / "results" / "parameters.json"
DEFAULT_OUTPUT = ROOT / "benchmark" / "results" / VERSION
FACTORIAL = {"A": (False, False), "B": (True, False), "C": (False, True), "D": (True, True)}
METHODS = ("paper", "retuned", *FACTORIAL)
BASE_METRICS = ("auprc", "spearman", "sensitivity", "specificity", "scored_fraction")
RATES = dict(zip(("low", "medium", "high"), D_RATES))
RATE_PAIRS = (("low", "medium"), ("medium", "high"), ("low", "high"))
RATE_AUROCS = tuple(f"auroc_{a}_{b}" for a, b in RATE_PAIRS)
SUITE_METRICS = {
    "motif": ("motif_iou", "motif_recall"),
    "mutation": ("rate_spearman", *RATE_AUROCS),
}
METHOD_CONTRASTS = {
    "retuned-paper": (("retuned", 1), ("paper", -1)),
    "D-retuned": (("D", 1), ("retuned", -1)),
    "D-paper": (("D", 1), ("paper", -1)),
}
ABLATION_CONTRASTS = {
    **{f"{a}-{b}": ((a, 1), (b, -1)) for a, b in (("B", "A"), ("C", "A"), ("D", "B"), ("D", "C"))},
    "D-A": (("D", 1), ("A", -1)),
    "interaction": (("D", 1), ("B", -1), ("C", -1), ("A", 1)),
}


def load_settings(path):
    saved = json.loads(path.read_text(encoding="utf-8"))
    if saved["context_version"] != METHOD_VERSION or set(saved["rvne"]) != {"r", "s1", "s2"}:
        raise ValueError("expected the frozen SCAW v2 retuning output")
    return RVNEParameters(**saved["rvne"]), context_from_settings(saved["context"]), saved["rvne_tuning"]


def load_column_parameters(path):
    values = json.loads(path.read_text(encoding="utf-8")).get("column_rvne")
    if values is None:
        return None
    if set(values) != {"r", "s1", "s2"}:
        raise ValueError("column_rvne must specify r, s1, and s2")
    return RVNEParameters(**values)


def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_inputs(manifest, tuning):
    records = read_tsv(manifest)
    required = {"dataset_id", "family_id", "replicate_id", "split", "suite", "condition",
                "seed", "size", "length", "fasta", "truth"}
    if not records or not required.issubset(records[0]):
        raise ValueError("manifest is empty or lacks required columns")
    seen_ids, seen_replicates, family_splits, sequence_splits, seed_owners = set(), set(), {}, {}, {}
    tuning_groups = set(tuning["validation_seed_groups"]) | set(tuning["test_seed_groups"])
    inputs = []
    for row in records:
        dataset, family, split, suite = (row[key] for key in ("dataset_id", "family_id", "split", "suite"))
        seed = int(row["seed"])
        replicate = int(row["replicate_id"])
        condition = row["condition"] or ""
        identity = (family, suite, condition, replicate)
        valid_condition = condition == "all"
        if suite == "motif":
            valid_condition = condition.isascii() and condition.isdecimal() and int(condition) > 0
        elif suite == "indel":
            valid_condition = condition in GAP_REGIMES
        if (not dataset or not family or replicate < 1 or not valid_condition or
                split not in ("validation", "test") or suite not in SUITES or
                dataset in seen_ids or identity in seen_replicates or
                family_splits.setdefault(family, split) != split or
                seed_owners.setdefault(seed, (family, replicate)) != (family, replicate) or
                seed // 100 in tuning_groups):
            raise ValueError(f"invalid, duplicated or overlapping benchmark dataset: {dataset}")
        seen_ids.add(dataset)
        seen_replicates.add(identity)
        fasta, truth = (manifest.parent / row[key] for key in ("fasta", "truth"))
        with fasta.open(encoding="utf-8-sig") as handle:
            alignment = read_fasta(handle)
        sequences = hashlib.sha256("\n".join(sorted(alignment.sequences)).encode("ascii")).hexdigest()
        if sequence_splits.setdefault(sequences, split) != split:
            raise ValueError(f"identical alignment sequences across validation and test: {dataset}")
        gaps = sum(sequence.count(symbol) for sequence in alignment.sequences for symbol in GAPS)
        record = dict(row, replicate_id=replicate, actual_gap=gaps / (alignment.size * alignment.length),
                      fasta_sha256=fingerprint(fasta), truth_sha256=fingerprint(truth))
        if row.get("metadata"):
            record["metadata_sha256"] = fingerprint(manifest.parent / row["metadata"])
        data = family_from_records({**row, "pattern": suite}, alignment, read_tsv(truth))
        inputs.append((record, data))
    return inputs


def score_methods(sites, retuned, context, *, column_parameters=None):
    coverage = sites.coverage
    raw = score_optimized(sites, retuned)
    paper = score_optimized(sites, DEFAULT_PARAMETERS)
    column = raw if column_parameters in (None, retuned) else score_optimized(sites, column_parameters)
    scores = {"paper": paper * coverage, "retuned": column * coverage}
    for name, (segment_aware, center_weighted) in FACTORIAL.items():
        scores[name] = contextual_scores(raw, coverage, "uniform", context,
                                        segment_aware=segment_aware, center_weighted=center_weighted).scores
    if column_parameters is not None:
        scores["column_shared"] = raw * coverage
    return scores


def calibrate(inputs, retuned, context, *, column_parameters=None):
    scores, labels = defaultdict(list), defaultdict(list)
    for row, family in inputs:
        if row["split"] != "validation":
            continue
        suite = row["suite"]
        valid = family.sites.valid
        labels[suite].extend(family.truth.conserved[valid].tolist())
        for method, values in score_methods(family.sites, retuned, context, column_parameters=column_parameters).items():
            scores[suite, method].extend(np.round(values[valid], 12).tolist())
    if not scores:
        raise ValueError("manifest needs validation alignments")
    return {(suite, method): select_threshold(values, labels[suite])
            for (suite, method), values in scores.items()}


def motif_metrics(scores, labels, threshold):
    predicted = np.isfinite(scores) & (np.round(scores, 12) >= threshold)
    return dict(motif_iou=region_iou(predicted, labels, np.ones_like(labels)),
                motif_recall=float(np.count_nonzero(predicted & labels) / labels.sum()) if labels.any() else np.nan)


def rate_metrics(scores, rates):
    valid = np.isfinite(scores)
    scores, rates = np.round(scores[valid], 12), rates[valid]
    result = {"rate_spearman": float(correlations(-scores, rates, rank=True))}
    for lower, higher in RATE_PAIRS:
        selected = (rates == RATES[lower]) | (rates == RATES[higher])
        labels = rates[selected] == RATES[higher]
        result[f"auroc_{lower}_{higher}"] = (roc_auc((-scores[selected]).tolist(), labels.tolist())
                                             if labels.any() and not labels.all() else np.nan)
    for name, rate in RATES.items():
        values = scores[rates == rate]
        result[f"mean_score_{name}"] = float(np.mean(values)) if values.size else np.nan
    return result


def evaluate(inputs, retuned, context, thresholds, *, column_parameters=None):
    rows = []
    for row, family in inputs:
        if row["split"] != "test":
            continue
        suite = row["suite"]
        truth = family.truth
        if (suite, "paper") not in thresholds:
            raise ValueError(f"no validation alignments for test suite {suite!r}")
        for method, scores in score_methods(family.sites, retuned, context, column_parameters=column_parameters).items():
            threshold = thresholds[suite, method]
            metrics = site_metrics(scores, truth.truth, truth.conserved, threshold)
            if suite == "motif":
                metrics.update(motif_metrics(scores, truth.conserved, threshold))
            if suite == "mutation":
                metrics.update(rate_metrics(scores, truth.rates))
            rows.append(dict(row, method=method, threshold=threshold, **metrics))
    if not rows:
        raise ValueError("manifest needs test alignments")
    return rows


def save_tables(output, rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["suite"], row["condition"]].append(row)
    all_families, all_summary, all_deltas, all_pairs = [], [], [], []
    for (suite, condition), group in sorted(groups.items()):
        metrics = BASE_METRICS + SUITE_METRICS.get(suite, ())
        macro_metrics = metrics + (tuple(f"mean_score_{rate}" for rate in RATES) if suite == "mutation" else ())
        keys = dict(suite=suite, condition=condition)
        families = summarize_families(group, macro_metrics)
        all_families.extend(dict(keys, **row) for row in families)
        methods = tuple(dict.fromkeys(row["method"] for row in families))
        for method in methods:
            subset = [row for row in families if row["method"] == method]
            for metric in macro_metrics:
                values = [row[metric] for row in subset if np.isfinite(row[metric])]
                all_summary.append(dict(keys, method=method, metric=metric, n_valid=len(values),
                                        n_expected=len(subset), mean=float(np.mean(values)) if values else np.nan))
        contrasts = METHOD_CONTRASTS | ABLATION_CONTRASTS
        if "column_shared" in methods:
            contrasts["D-column_shared"] = (("D", 1), ("column_shared", -1))
        deltas, pairs = paired_rows(group, metrics, contrasts)
        all_deltas.extend(dict(keys, **row) for row in deltas)
        all_pairs.extend(dict(keys, **row) for row in pairs)
    for name, table in (("replicates", rows), ("families", all_families), ("summary", all_summary),
                        ("paired_families", all_deltas), ("paired_summary", all_pairs)):
        write_tsv(output / f"{name}.tsv", table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_INPUTS / "manifest.tsv")
    parser.add_argument("--parameters", type=Path, default=DEFAULT_SETTINGS)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    try:
        retuned, context, tuning = load_settings(args.parameters)
        column = load_column_parameters(args.parameters)
        inputs = load_inputs(args.manifest, tuning)
        thresholds = calibrate(inputs, retuned, context, column_parameters=column)
        rows = evaluate(inputs, retuned, context, thresholds, column_parameters=column)
        args.output.mkdir(parents=True)
        save_tables(args.output, rows)
        write_tsv(args.output / "inputs.tsv", [row for row, _ in inputs])
        write_tsv(args.output / "thresholds.tsv", [dict(suite=suite, method=method, threshold=threshold)
                  for (suite, method), threshold in thresholds.items()])
        metadata = dict(manifest=args.manifest.as_posix(), manifest_sha256=fingerprint(args.manifest),
                        parameters=args.parameters.as_posix(), parameters_sha256=fingerprint(args.parameters),
                        paper_rvne=asdict(DEFAULT_PARAMETERS), retuned_rvne=asdict(column or retuned),
                        scaw_rvne=asdict(retuned),
                        context_version=METHOD_VERSION, context=asdict(context), window_radius=WINDOW_RADIUS,
                        center_weight=.5, maximum_column_gap=.3, factorial=FACTORIAL,
                        threshold_protocol="Youden J on pooled scorable validation columns per suite and method; highest cutoff breaks ties",
                        tuning_seed_groups=tuning, bootstrap_seed=BOOTSTRAP_SEED,
                        bootstrap_samples=BOOTSTRAP_SAMPLES, tie_tolerance=TIE_TOLERANCE,
                        python=platform.python_version(), numpy=np.__version__)
        metadata["source_sha256"] = {path: fingerprint(ROOT / path) for path in (
            "benchmark/generate_expansion.py", "benchmark/run_expansion.py", "benchmark/paired_statistics.py",
            "benchmark/rvne_evaluation.py", "benchmark/metrics.py", "data_generation/indelible.py",
            "data_generation/rvne_simulation.py", "baseline/scoring_methods/rvne.py",
            "scaw_rvne/rvne_optimized.py", "scaw_rvne/scaw.py",
        )}
        (args.output / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"error: {error}\n")
    print(f"Evaluated {sum(row['split'] == 'test' for row, _ in inputs)} test alignments in {args.output}")


if __name__ == "__main__":
    main()
