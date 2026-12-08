"""Evaluate frozen scoring methods with family-blocked uncertainty estimates."""

import argparse
from collections import Counter, defaultdict
from dataclasses import asdict
from itertools import combinations, groupby
import json
from math import ceil
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from baseline.column_wise_scoring import read_fasta
from baseline.existing_methods import DEFAULT_PARAMETERS, score_reference, site_profiles
from scaw_rvne.rvne_optimized import score_optimized
from scaw_rvne.scaw import METHOD_VERSION, WINDOW_RADIUS, contextual_scores
from ..metrics import average_precision, roc_auc
from ..paired_statistics import BOOTSTRAP_SAMPLES, BOOTSTRAP_SEED, bootstrap_interval, paired_rows, summarize_families
from ..scoring import DEFAULT_SETTINGS, load_settings, named_baselines
from ..storage import RUNS, fingerprint, read_result, read_tsv, write_tsv
from . import acquire
from .build_dataset import VERSION, require, validate


OUTPUT = RUNS / VERSION
TEST_DATA = acquire.DATA / "expanded_v3"
TEST_SETTINGS = "pfam_followup_parameter_grid/parameters_by_{criterion}.json"
METRICS = ("auroc_vs_unannotated", "auprc_vs_unannotated", "recall_at_5pct", "recall_at_10pct",
           "apparent_precision_at_5pct", "apparent_precision_at_10pct", "median_positive_rank",
           "median_normalized_positive_rank", "mean_positive_rank_percentile")
# Positive paired deltas are favorable even for ranks, where smaller is better.
LOWER_IS_BETTER = {"median_positive_rank", "median_normalized_positive_rank"}
GAPS = (.3, .5)


def score_methods(alignment, gap, parameters, context, *, column_parameters=None):
    sites = site_profiles(alignment, gap)
    retuned = score_optimized(sites, parameters)
    column = retuned if column_parameters in (None, parameters) else score_optimized(sites, column_parameters)
    scores = {
        **named_baselines(sites, alignment),
        "rvne_published": score_reference(sites, DEFAULT_PARAMETERS) * sites.coverage,
        "rvne_retuned": column * sites.coverage,
        "scaw_rvne": contextual_scores(retuned, sites.coverage, "uniform", context,
                                      segment_aware=True, center_weighted=True).scores,
    }
    if column_parameters is not None:
        scores["rvne_shared"] = retuned * sites.coverage
    for method, values in scores.items():
        require(values.shape == sites.valid.shape and not np.isinf(values).any(), f"invalid scores for {method}")
    return sites.valid, scores


def rank_metrics(scores, positive):
    """Average tied ranks and average top-K recovery over the tie at the cutoff."""
    positives = int(np.count_nonzero(positive))
    if not 0 < positives < len(scores):
        return {}, np.zeros(len(scores))
    order = np.argsort(-scores, kind="stable")
    ranks = np.empty(len(scores), dtype=float)
    ks = {fraction: max(1, ceil(fraction / 100 * len(scores))) for fraction in (5, 10)}
    recovered = dict.fromkeys(ks, 0.)
    start = 0
    for _, group in groupby(order, key=lambda index: scores[index]):
        indices = list(group)
        stop = start + len(indices)
        ranks[indices] = (start + 1 + stop) / 2
        for fraction, k in ks.items():
            recovered[fraction] += np.count_nonzero(positive[indices]) * min(1, max(0, k - start) / len(indices))
        start = stop
    normalized = (ranks[positive] - 1) / (len(scores) - 1)
    result = dict(auroc_vs_unannotated=roc_auc(scores.tolist(), positive.tolist()),
                  auprc_vs_unannotated=average_precision(scores, positive),
                  median_positive_rank=float(np.median(ranks[positive])),
                  median_normalized_positive_rank=float(np.median(normalized)),
                  mean_positive_rank_percentile=float(1 - np.mean(normalized)))
    for fraction, k in ks.items():
        result[f"recall_at_{fraction}pct"] = recovered[fraction] / positives
        result[f"apparent_precision_at_{fraction}pct"] = recovered[fraction] / k
    require(all(np.isfinite(value) and 0 <= value <= (len(scores) if key == "median_positive_rank" else 1)
                for key, value in result.items()), "metric outside its valid range")
    return result, ranks


def evaluate(root, output, settings):
    validation = validate(root)
    parameters, context, _, column_parameters = load_settings(settings)
    manifest = json.loads((root / "manifests/dataset_manifest.json").read_text(encoding="utf-8"))
    primary_gap = manifest["selection"]["gap_threshold"]
    gap_thresholds = tuple(dict.fromkeys((primary_gap, GAPS[1])))
    families = read_tsv(root / "manifests/family_manifest.tsv")
    annotations, swissprot = defaultdict(list), defaultdict(list)
    for row in read_tsv(root / "manifests/residue_labels.tsv"):
        annotations[row["instance_id"]].append(row)
    for row in read_tsv(root / "processed/annotations/swissprot_features.tsv"):
        if row["column"]:
            swissprot[row["instance_id"]].append(row)
    column_masks = defaultdict(set)
    for row in read_tsv(root / "processed/annotations/column_labels.tsv"):
        if row["uniprot_position"]:
            column_masks[row["instance_id"]].add((int(row["column"]), int(row["uniprot_position"])))
    rows, raw_scores, positive_ranks = [], [], []
    for family in families:
        iid = family["instance_id"]
        with (root / family["msa"]).open(encoding="ascii") as handle:
            alignment = read_fasta(handle)
        start, end = int(family["domain_start"]), int(family["domain_end"])
        reference = np.zeros(alignment.length, dtype=bool)
        for col, position in column_masks[iid]:
            if start <= position <= end:
                reference[col - 1] = True
        role_columns = defaultdict(set)
        for record in annotations[iid]:
            column = int(record["column"])
            role_columns["all_catalytic"].add(column)
            roles = set(record["role_types"].split(","))
            for role in ("reactant", "interaction", "spectator"):
                if role in roles:
                    role_columns[role].add(column)
        role_columns["strict_reactant_interaction"] = role_columns["reactant"] | role_columns["interaction"]
        swiss_columns = defaultdict(set)
        for record in swissprot[iid]:
            swiss_columns[record["feature_type"]].add(int(record["column"]))
        cohorts = [("mcsa", key, role_columns[key], role_columns["all_catalytic"])
                   for key in ("all_catalytic", "reactant", "interaction", "spectator", "strict_reactant_interaction")]
        all_swiss = set().union(*swiss_columns.values())
        cohorts.extend(("swissprot", key, subset, all_swiss) for key, subset in sorted(swiss_columns.items()))
        coordinates = np.arange(1, alignment.length + 1)
        for gap in gap_thresholds:
            valid, methods = score_methods(alignment, gap, parameters, context, column_parameters=column_parameters)
            common = valid & reference & np.logical_and.reduce([np.isfinite(values) for values in methods.values()])
            raw_scores.extend(dict(instance_id=iid, gap_threshold=gap, column=index + 1,
                                   eligible=int(common[index]), reference_domain=int(reference[index]),
                                   gap_and_profile_valid=int(valid[index]),
                                   **{method: values[index] if np.isfinite(values[index]) else None
                                      for method, values in methods.items()}) for index in range(alignment.length))
            for source, subset, positives, all_known in cohorts:
                mask = common & ~np.isin(coordinates, sorted(all_known - positives))
                flags = np.isin(coordinates[mask], sorted(positives))
                n_pos, n_background = int(flags.sum()), int((~flags).sum())
                reason = "" if n_pos and n_background else "no_eligible_positive" if not n_pos else "no_background"
                for method, values in methods.items():
                    metrics, ranks = rank_metrics(np.round(values[mask], 12), flags)
                    rows.append(dict(instance_id=iid, family_id=family["pfam"], clan=family["clan"],
                                     replicate_id=iid, source=source, subset=subset, gap_threshold=gap, method=method,
                                     actual_gap=float(family["mean_gap_fraction"]),
                                     positive_columns=n_pos, background_columns=n_background,
                                     positive_prevalence=n_pos / len(flags) if len(flags) else None,
                                     positives_outside_reference=int(np.isin(coordinates[~reference], sorted(positives)).sum()),
                                     positives_excluded_by_gap_or_empty_profile=int(np.isin(coordinates[reference & ~valid],
                                                                                           sorted(positives)).sum()),
                                     positive_columns_with_undefined_method_score=int(
                                         np.isin(coordinates[reference & valid & ~common], sorted(positives)).sum()),
                                     method_undefined_in_base_mask=int(np.count_nonzero(reference & valid & ~np.isfinite(values))),
                                     metric_status=reason or "valid", **{metric: metrics.get(metric) for metric in METRICS}))
                    if not reason:
                        positive_ranks.extend(dict(instance_id=iid, family_id=family["pfam"], source=source,
                                                   subset=subset, gap_threshold=gap, method=method,
                                                   column=int(col), rank=float(rank), evaluated_columns=len(flags),
                                                   normalized_rank=float((rank - 1) / (len(flags) - 1)))
                                              for col, rank in zip(coordinates[mask][flags], ranks[flags]))
    instance_groups = defaultdict(list)
    for row in rows:
        instance_groups[row["source"], row["subset"], row["gap_threshold"]].append(row)
    family_metrics, summary, comparisons = [], [], []
    for (source, subset, gap), group in sorted(instance_groups.items()):
        key = dict(source=source, subset=subset, gap_threshold=gap)
        numeric = [dict(row, **{metric: row[metric] if row[metric] is not None else np.nan for metric in METRICS})
                   for row in group]
        by_family = summarize_families(numeric, METRICS)
        family_metrics.extend(dict(key, **row) for row in by_family)
        method_names = sorted({row["method"] for row in group})
        for method in method_names:
            expected_n = sum(row["method"] == method for row in by_family)
            for metric in METRICS:
                values = [row[metric] for row in by_family if row["method"] == method and np.isfinite(row[metric])]
                individual = [row[metric] for row in group if row["method"] == method and row[metric] is not None]
                low, high = bootstrap_interval(values)
                summary.append(dict(key, method=method, metric=metric, n_families=len(values),
                                    expected_families=expected_n, n_instances=len(individual),
                                    family_macro_mean=float(np.mean(values)) if values else None,
                                    family_median=float(np.median(values)) if values else None,
                                    instance_mean=float(np.mean(individual)) if individual else None,
                                    instance_median=float(np.median(individual)) if individual else None,
                                    ci_low=low, ci_high=high,
                                    ci_status="available" if len(values) >= 2 else "fewer_than_two_families"))
        contrasts = {f"{a} - {b}": ((a, 1), (b, -1)) for a, b in combinations(method_names, 2)}
        oriented = [dict(row, **{metric: -row[metric] for metric in LOWER_IS_BETTER}) for row in numeric]
        _, paired = paired_rows(oriented, METRICS, contrasts)
        comparisons.extend(dict(key, ci_status="available" if row["n_valid"] >= 2 else "fewer_than_two_families",
                                **row) for row in paired)
    mapping = read_tsv(root / "manifests/mapping_audit.tsv")
    exclusions = read_tsv(root / "manifests/excluded_candidates.tsv")
    statuses = [dict(source=source, status=status, count=count) for source, records in
                (("mapping_attempt", mapping), ("excluded_candidate", exclusions))
                for status, count in sorted(Counter(r["mapping_status"] for r in records).items())]
    tables = {
        "metrics_by_instance": (rows, ("instance_id", "family_id", "method", *METRICS)),
        "metrics_by_family": (family_metrics, ("family_id", "method", *METRICS)),
        "method_summary": (summary, ("method", "metric", "n_families")),
        "pairwise_comparison": (comparisons, ("contrast", "metric", "n_valid")),
        "positive_site_ranks": (positive_ranks, ("instance_id", "method", "column", "rank")),
        "column_scores": (raw_scores, ("instance_id", "gap_threshold", "column", "eligible")),
        "mapping_summary": (statuses, ("source", "status", "count")),
    }
    for name, (records, fields) in tables.items():
        clean = [{k: None if isinstance(v, (float, np.floating)) and not np.isfinite(v) else v
                  for k, v in row.items()} for row in records]
        write_tsv(output / f"{name}.tsv", clean, fields)
    acquire.write_json(output / "validation_summary.json", dict(
        validation, dataset_statistics=manifest["statistics"], dataset_cohort=manifest["cohort"],
        frozen_parameters_sha256=fingerprint(settings), frozen_parameter_source=settings.name,
        paper_rvne=asdict(DEFAULT_PARAMETERS), retuned_rvne=asdict(parameters), context=asdict(context),
        context_version=METHOD_VERSION, window_radius=WINDOW_RADIUS, gap_thresholds=gap_thresholds,
        primary_gap_threshold=primary_gap,
        bootstrap_seed=BOOTSTRAP_SEED, bootstrap_draws=BOOTSTRAP_SAMPLES,
        family_clans={row["pfam"]: row["clan"] for row in families if row["clan"]},
        metric_status_counts=dict(Counter(row["metric_status"] for row in rows))))
    return validation


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=TEST_DATA, help="dataset (default: bundled held-out Pfam cohort)")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--parameters", type=Path, help="frozen parameters (default: validation AUPRC for the test cohort)")
    args = parser.parse_args()
    try:
        split = args.data / "benchmark2_split.json"
        if split.is_file() and not (args.data / "manifests/dataset_manifest.json").is_file():
            from .replay import replay_verified

            output = args.output or OUTPUT / "verified_test"
            if args.parameters is None:
                member = TEST_SETTINGS.format(criterion="auprc")
                with TemporaryDirectory() as directory:
                    settings = Path(directory) / Path(member).name
                    settings.write_bytes(read_result(member))
                    replay_verified(args.data, output, settings, split=split)
            else:
                replay_verified(args.data, output, args.parameters, split=split)
            print((output / "validation_summary.json").read_text(encoding="utf-8"), end="")
        else:
            print(acquire.json_text(evaluate(args.data, args.output or OUTPUT, args.parameters or DEFAULT_SETTINGS)))
    except (OSError, ValueError, KeyError) as error:
        print(f"Evaluation failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
