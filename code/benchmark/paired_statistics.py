"""Replicate-matched contrasts and percentile bootstrap over independent families."""

from collections import defaultdict

import numpy as np


BOOTSTRAP_SEED = 2071
BOOTSTRAP_SAMPLES = 10_000
TIE_TOLERANCE = 1e-12


def bootstrap_interval(deltas, seed=BOOTSTRAP_SEED):
    if len(deltas) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    values = np.asarray(deltas)
    means = np.concatenate([rng.choice(values, (100, len(values))).mean(axis=1)
                            for _ in range(BOOTSTRAP_SAMPLES // 100)])
    return np.quantile(means, (.025, .975)).tolist()


def summarize_families(rows, metrics):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["family_id"], row["method"]].append(row)
    result = []
    for (family, method), group in sorted(grouped.items()):
        measures = {}
        for metric in ("actual_gap", *metrics):
            values = [row[metric] for row in group if np.isfinite(row[metric])]
            measures[metric] = float(np.mean(values)) if values else np.nan
        result.append(dict(family_id=family, method=method, replicates=len(group), **measures))
    return result


def paired_rows(rows, metrics, contrasts):
    by_family = defaultdict(lambda: defaultdict(dict))
    for row in rows:
        by_family[row["family_id"]][row["replicate_id"]][row["method"]] = row
    details, summary = [], []
    for contrast, terms in contrasts.items():
        for metric in metrics:
            deltas, invalid, partial = [], [], []
            for family, replicates in sorted(by_family.items()):
                valid_deltas, excluded = [], []
                for replicate, methods in sorted(replicates.items()):
                    values = [methods.get(name, {}).get(metric, np.nan) for name, _ in terms]
                    if np.isfinite(values).all():
                        valid_deltas.append(sum(value * weight for value, (_, weight) in zip(values, terms)))
                    else:
                        excluded.append(replicate)
                delta = float(np.mean(valid_deltas)) if valid_deltas else np.nan
                if valid_deltas:
                    deltas.append(delta)
                    if excluded:
                        partial.append(family)
                else:
                    invalid.append(family)
                details.append(dict(contrast=contrast, metric=metric, family_id=family, delta=delta,
                                    valid_replicates=len(valid_deltas), expected_replicates=len(replicates),
                                    excluded_replicates=",".join(map(str, excluded))))
            low, high = bootstrap_interval(deltas)
            wins = sum(delta > TIE_TOLERANCE for delta in deltas)
            losses = sum(delta < -TIE_TOLERANCE for delta in deltas)
            summary.append(dict(contrast=contrast, metric=metric, n_valid=len(deltas),
                                n_expected=len(by_family), invalid_families=",".join(invalid),
                                partial_families=",".join(partial),
                                mean_delta=float(np.mean(deltas)) if deltas else np.nan,
                                median_delta=float(np.median(deltas)) if deltas else np.nan,
                                ci_low=low, ci_high=high, wins=wins, ties=len(deltas) - wins - losses,
                                losses=losses))
    return details, summary
