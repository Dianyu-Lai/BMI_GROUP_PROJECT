"""Generate family-disjoint alignments or compare frozen RVNE and SCAW methods."""

import argparse
from collections import defaultdict
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import platform
import sys

import numpy as np

from baseline.column_wise_scoring import GAPS
from baseline.existing_methods import DEFAULT_PARAMETERS, RVNEParameters
from data_generation.indelible import Options, find_executable
from data_generation.rvne_simulation import D_RATES, DEFAULT_LENGTH, DEFAULT_SIZE, Region, simulate, write_simulation
from data_generation.suites import D_GAP_TARGETS
from scaw_rvne.rvne_optimized import score_optimized
from scaw_rvne.scaw import METHOD_VERSION, WINDOW_RADIUS, contextual_scores
from ..metrics import select_threshold
from ..paired_statistics import BOOTSTRAP_SAMPLES, BOOTSTRAP_SEED, TIE_TOLERANCE, paired_rows, summarize_families
from ..scoring import DEFAULT_SETTINGS, load_settings
from ..storage import PROJECT, RUNS, fingerprint, read_tsv, write_tsv
from .synthetic import correlations, load_family, rate_pair_auc, region_iou, site_metrics


VERSION = "scaw_expansion_v1"
DEFAULT_INPUTS = PROJECT / "data" / "benchmark1" / VERSION
SUITES = ("main", "motif", "indel", "mutation")
MOTIF_LENGTHS = (3, 5, 8)
GAP_REGIMES = dict(zip(("low", "medium", "high"), D_GAP_TARGETS))
GAP_PILOT_SEED = 76543
DEFAULT_OUTPUT = RUNS / VERSION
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


def design(family: int):
    yield "main", "all", dict(scenario="blocks", divergence=(.35, .7, 1.4)[(family - 1) % 3])
    for length in MOTIF_LENGTHS:
        yield "motif", str(length), dict(scenario="single-motif", motif_length=length)
    for regime in GAP_REGIMES:
        yield "indel", regime, dict(scenario="three-rate-blocks")
    yield "mutation", "all", dict(scenario="three-rate-blocks")


def generate(output, *, validation, test, replicates, size, length, executable):
    if min(validation, test, replicates) < 1 or replicates > 99 or validation + test > 9999:
        raise ValueError("require 1–99 replicates, both splits, and at most 9,999 families")
    if size < 2 or length < 4 * max(MOTIF_LENGTHS):
        raise ValueError("require at least two sequences and 32 ancestral positions")
    output.mkdir(parents=True)
    gap_regions = {}
    for regime, target in GAP_REGIMES.items():
        pilot_path = output / "gap_pilots" / regime
        pilot = simulate(size=size, length=length, scenario="three-rate-blocks", gaps=target,
                         seed=GAP_PILOT_SEED, executable=executable, work_dir=pilot_path)
        write_simulation(pilot, pilot_path / "alignment.fasta", pilot_path / "ground_truth.tsv", pilot_path)
        gap_regions[regime] = tuple(
            Region(part["ancestral_length"], part["rate"], replace(
                Options(), insertion_rate=part["options"]["insertion_rate"],
                deletion_rate=part["options"]["deletion_rate"]))
            for part in pilot.metadata["partitions"]
        )
    rows = []
    for family in range(1, validation + test + 1):
        split = "validation" if family <= validation else "test"
        for replicate in range(1, replicates + 1):
            for suite, condition, spec in design(family):
                seed = 800000 + 1_000_000 * SUITES.index(suite) + 100 * family + replicate
                dataset = f"{suite}-{condition}-f{family:04}-r{replicate:02}"
                folder = Path("runs") / dataset
                fasta, truth = folder / "alignment.fasta", folder / "ground_truth.tsv"
                sample = simulate(size=size, length=length, seed=seed, executable=executable,
                                  work_dir=output / folder, regions=gap_regions.get(condition) if suite == "indel" else None,
                                  **spec)
                write_simulation(sample, output / fasta, output / truth, output / folder)
                aligned = sample.alignment
                gap = sum(sequence.count("-") for sequence in aligned.sequences) / (aligned.size * aligned.length)
                rows.append(dict(dataset_id=dataset, family_id=f"f{family:04}", replicate_id=replicate,
                                 split=split, suite=suite, condition=condition, pattern=suite,
                                 scenario=spec["scenario"], seed=seed, size=aligned.size,
                                 length=aligned.length, ancestral_length=length,
                                 divergence=sample.metadata["requested_divergence"],
                                 mutation_rate_categories="low,high" if suite == "motif" else "low,medium,high",
                                 gap_category=condition if suite == "indel" else "none",
                                 target_gap=GAP_REGIMES[condition] if suite == "indel" else "", actual_gap=gap,
                                 motif_length=spec.get("motif_length", ""), fasta=fasta.as_posix(),
                                 truth=truth.as_posix(), metadata=(folder / "metadata.json").as_posix()))
    write_tsv(output / "manifest.tsv", rows)
    return len(rows)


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
        family_record = load_family(manifest.parent, {**row, "pattern": suite})
        alignment = family_record.truth.alignment
        sequences = hashlib.sha256("\n".join(sorted(alignment.sequences)).encode("ascii")).hexdigest()
        if sequence_splits.setdefault(sequences, split) != split:
            raise ValueError(f"identical alignment sequences across validation and test: {dataset}")
        gaps = sum(sequence.count(symbol) for sequence in alignment.sequences for symbol in GAPS)
        record = dict(row, replicate_id=replicate, actual_gap=gaps / (alignment.size * alignment.length),
                      fasta_sha256=fingerprint(fasta), truth_sha256=fingerprint(truth))
        if row.get("metadata"):
            record["metadata_sha256"] = fingerprint(manifest.parent / row["metadata"])
        inputs.append((record, family_record))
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
        result[f"auroc_{lower}_{higher}"] = rate_pair_auc(
            -scores, rates, positive_rate=RATES[higher], negative_rate=RATES[lower])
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


def generate_cli(argv):
    parser = argparse.ArgumentParser(description="Generate INDELible alignments and a split manifest.")
    parser.add_argument("--output", type=Path, default=RUNS / f"{VERSION}_inputs")
    parser.add_argument("--validation-families", type=int, default=6)
    parser.add_argument("--test-families", type=int, default=12)
    parser.add_argument("--replicates", type=int, default=2)
    parser.add_argument("--size", type=int, default=DEFAULT_SIZE)
    parser.add_argument("--length", type=int, default=DEFAULT_LENGTH)
    parser.add_argument("--indelible-bin", type=Path)
    args = parser.parse_args(argv)
    try:
        count = generate(args.output, validation=args.validation_families, test=args.test_families,
                         replicates=args.replicates, size=args.size, length=args.length,
                         executable=find_executable(args.indelible_bin))
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"error: {error}\n")
    print(f"Generated {count} alignments in {args.output}")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "generate":
        return generate_cli(argv[1:])
    parser = argparse.ArgumentParser(description=__doc__, epilog="Use 'generate --help' for generate options.")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_INPUTS / "manifest.tsv")
    parser.add_argument("--parameters", type=Path, default=DEFAULT_SETTINGS)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    try:
        retuned, context, tuning, column = load_settings(args.parameters)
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
        metadata["source_sha256"] = {path: fingerprint(PROJECT / path) for path in (
            "benchmark/code/benchmark1/run_expansion.py",
            "benchmark/code/benchmark1/synthetic.py", "benchmark/code/paired_statistics.py",
            "benchmark/code/storage.py", "benchmark/code/scoring.py", "benchmark/code/metrics.py",
            "data_generation/indelible.py",
            "data_generation/rvne_simulation.py", "baseline/existing_methods.py",
            "scaw_rvne/rvne_optimized.py", "scaw_rvne/scaw.py",
        )}
        (args.output / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"error: {error}\n")
    print(f"Evaluated {sum(row['split'] == 'test' for row, _ in inputs)} test alignments in {args.output}")


if __name__ == "__main__":
    main()
