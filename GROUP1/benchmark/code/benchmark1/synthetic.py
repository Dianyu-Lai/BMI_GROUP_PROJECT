"""Load simulated cases and measure their known site and segment truth."""

from collections import defaultdict
import csv
from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
import json
from statistics import mean, stdev
from time import perf_counter
from zipfile import ZipFile

import numpy as np

from baseline.column_wise_scoring import read_fasta
from baseline.existing_methods import RVNEParameters, SiteProfiles, score_reference, site_profiles
from data_generation.rvne_simulation import Simulation
from scaw_rvne.rvne_optimized import score_optimized
from scaw_rvne.scaw import ContextParameters, contextual_scores
from ..metrics import average_precision, roc_auc, select_threshold
from ..scoring import named_baselines
from ..storage import PROJECT, RAW_RESULTS, STUDY, load_study_settings, read_result, read_tsv


@dataclass(frozen=True)
class Family:
    seed: int
    scenario: str
    settings: dict
    truth: Simulation
    sites: SiteProfiles


def family_from_records(row, alignment, truth) -> Family:
    seed = int(row["seed"])
    if (alignment.size, alignment.length) != (int(row["size"]), int(row["length"])):
        raise ValueError(f"alignment dimensions disagree with the manifest for seed {seed}")
    positions = [int(site["position"]) for site in truth]
    if positions != list(range(1, alignment.length + 1)):
        raise ValueError(f"truth must cover every aligned position in order for seed {seed}")
    rates = np.array([float(site["rate"]) for site in truth])
    conservation = np.array([float(site["conservation"]) for site in truth])
    labels = np.array([int(site["conserved"]) for site in truth])
    markers = np.array([int(site["boundary_before"]) for site in truth])
    boundaries = tuple(np.flatnonzero(markers).tolist())
    if (not np.all(np.isfinite(rates) & (rates >= 0)) or
            not np.all((0 <= conservation) & (conservation <= 1)) or
            not np.all(np.isin(labels, (0, 1))) or
            not np.all(np.isin(markers, (0, 1))) or
            boundaries != tuple((np.flatnonzero(np.diff(rates)) + 1).tolist())):
        raise ValueError(f"invalid rates, conservation values, labels or boundaries for seed {seed}")
    simulation = Simulation(alignment, rates, conservation, labels.astype(bool), boundaries)
    return Family(seed, row["pattern"], row, simulation, site_profiles(alignment))


def load_family(directory, row):
    with (directory / row["fasta"]).open(encoding="utf-8-sig") as handle:
        alignment = read_fasta(handle)
    return family_from_records(row, alignment, read_tsv(directory / row["truth"]))


def load_manifests(paths):
    families = []
    for manifest in paths:
        records = read_tsv(manifest)
        if not records:
            raise ValueError(f"manifest contains no alignments: {manifest}")
        families.extend(load_family(manifest.parent, row) for row in records)
    if len({family.seed for family in families}) != len(families):
        raise ValueError("input manifests repeat a family seed")
    return families


def _ranks(values: np.ndarray) -> np.ndarray:
    """Vectorized average ranks along the final axis, including tied values."""
    order = np.argsort(values, axis=-1, kind="stable")
    sorted_values = np.take_along_axis(values, order, axis=-1)
    indices = np.arange(values.shape[-1])
    different = sorted_values[..., 1:] != sorted_values[..., :-1]
    starts = np.maximum.accumulate(np.where(
        np.concatenate((np.ones_like(sorted_values[..., :1], dtype=bool), different), axis=-1),
        indices, 0), axis=-1)
    ends = np.minimum.accumulate(np.where(
        np.concatenate((different, np.ones_like(sorted_values[..., :1], dtype=bool)), axis=-1),
        indices, len(indices) - 1)[..., ::-1], axis=-1)[..., ::-1]
    ranks = np.empty_like(values, dtype=float)
    np.put_along_axis(ranks, order, (starts + ends) / 2, axis=-1)
    return ranks


def correlations(values: np.ndarray, truth: np.ndarray, *, rank: bool = False) -> np.ndarray:
    """Correlate each row with one shared target, allowing undefined rows."""
    if truth.size < 2:
        return np.full(values.shape[:-1], np.nan)
    if rank:
        values, truth = _ranks(np.round(values, 12)), _ranks(truth)
    x = values - values.mean(axis=-1, keepdims=True)
    y = truth - truth.mean()
    denom = np.linalg.norm(x, axis=-1) * np.linalg.norm(y)
    return np.divide(x @ y, denom, out=np.full(np.shape(denom), np.nan), where=denom > 1e-15)


def site_metrics(scores: np.ndarray, truth: np.ndarray, labels: np.ndarray,
                 threshold: float) -> dict[str, float]:
    """Measure site performance on the scores the method actually emitted."""
    valid = np.isfinite(scores)
    scores = np.round(scores[valid], 12)
    truth, labels = truth[valid], labels[valid]
    positive, negative = int(labels.sum()), int((~labels).sum())
    enough = positive and negative
    return {
        "scored_fraction": float(valid.mean()),
        "spearman": float(correlations(scores, truth, rank=True)),
        "pearson": float(correlations(scores, truth)),
        "auroc": roc_auc(scores.tolist(), labels.tolist()) if enough else float("nan"),
        "auprc": average_precision(scores, labels),
        "sensitivity": float(np.count_nonzero(labels & (scores >= threshold)) / positive)
        if positive else float("nan"),
        "specificity": float(np.count_nonzero(~labels & (scores < threshold)) / negative)
        if negative else float("nan"),
    }


def boundary_metrics(predicted: tuple[int, ...], truth: tuple[int, ...],
                     tolerance: int = 2) -> tuple[float, float, float]:
    """Match sorted boundaries one-to-one within a prespecified tolerance."""
    i = j = matches = 0
    while i < len(predicted) and j < len(truth):
        delta = predicted[i] - truth[j]
        if abs(delta) <= tolerance:
            matches += 1
            i += 1
            j += 1
        elif delta < 0:
            i += 1
        else:
            j += 1
    if not predicted and not truth:
        return 1., 1., 1.
    return (matches / len(predicted) if predicted else 0.,
            matches / len(truth) if truth else 0.,
            2 * matches / (len(predicted) + len(truth)))


def region_iou(prediction: np.ndarray, labels: np.ndarray, valid: np.ndarray) -> float:
    """Intersection over union of contiguous positive masks on evaluated coordinates."""
    union = np.count_nonzero((prediction | labels) & valid)
    return float(np.count_nonzero(prediction & labels & valid) / union) if union else float("nan")


def rate_pair_auc(scores, rates, *, positive_rate, negative_rate):
    selected = (rates == positive_rate) | (rates == negative_rate)
    labels = rates[selected] == positive_rate
    if not labels.any() or labels.all():
        return np.nan
    return roc_auc(scores[selected].tolist(), labels.tolist())


def segment_region_iou(segments, sites, conserved, threshold):
    predicted = np.zeros(len(sites.valid), dtype=bool)
    for segment in segments:
        region = slice(segment.start, segment.stop)
        mean_coverage = sites.coverage[region][sites.valid[region]].mean()
        predicted[region] = round(segment.mean * mean_coverage, 12) >= threshold
    return region_iou(predicted, conserved, sites.valid)


METRICS = ("scored_fraction", "spearman", "pearson", "auroc", "auprc", "sensitivity", "specificity",
           "boundary_precision", "boundary_recall", "boundary_f1", "region_iou", "segments",
           "median_window", "singleton_fraction")


def summarize(rows: list[dict], metrics: tuple[str, ...] = METRICS) -> list[dict]:
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["method"], "all"].append(row)
        grouped[row["method"], row["scenario"]].append(row)
    summary = []
    for (method, scenario), group in sorted(grouped.items()):
        for metric in metrics:
            values = [row[metric] for row in group if np.isfinite(row.get(metric, np.nan))]
            if values:
                summary.append(dict(method=method, scenario=scenario, metric=metric, n=len(values),
                                    mean=mean(values), sd=stdev(values) if len(values) > 1 else 0.0))
    return summary


SCAW_METRICS = ("spearman", "auroc", "auprc", "sensitivity", "specificity", "scored_fraction",
           "boundary_f1", "boundary_f1_exact", "region_iou", "segments", "false_boundaries",
           "extra_boundaries", "missing_boundaries", "seconds")


SCAW_ABLATIONS = {"v2": "scaw", "v2_segment_mean": "segmentation", "fixed_uniform_7": "uniform"}


def calibrate_scaw(validation, rvne):
    scores, labels = {}, []
    sensitivity = []
    for family in validation:
        raw = score_optimized(family.sites, rvne)
        valid = family.sites.valid
        labels.extend(family.truth.conserved[valid].tolist())
        for name, mode in SCAW_ABLATIONS.items():
            result = contextual_scores(raw, family.sites.coverage, mode)
            scores.setdefault(name, []).extend(np.round(result.scores[valid], 12).tolist())
        for scale in (.5, 1., 2.):
            result = contextual_scores(raw, family.sites.coverage, "scaw", ContextParameters(scale))
            boundaries = tuple(s.stop for s in result.segments[:-1])
            sensitivity.append({"method": str(scale), "scenario": family.scenario,
                                "seed": family.seed, "penalty_scale": scale,
                                **site_metrics(result.scores, family.truth.truth,
                                               family.truth.conserved, 0.),
                                "boundary_f1": (boundary_metrics(boundaries, family.truth.boundaries)[-1]
                                                if family.scenario != "gradual" else np.nan),
                                "false_boundaries": (len(boundaries) if not family.truth.boundaries
                                                     and family.scenario != "gradual" else np.nan)})
    return {name: select_threshold(values, labels) for name, values in scores.items()}, sensitivity


def evaluate_scaw(inputs, cohort, rvne, thresholds):
    rows, provenance = [], []
    for family in inputs:
        sites, truth = family.sites, family.truth
        raw = score_optimized(sites, rvne)
        provenance.append({"cohort": cohort, "seed": family.seed,
                           "alignment_sha256": sha256(
                               "\n".join(truth.alignment.sequences).encode()).hexdigest(),
                           "rates_sha256": sha256(truth.rates.tobytes()).hexdigest(),
                           "size": truth.alignment.size, "columns": truth.alignment.length})
        for name, mode in SCAW_ABLATIONS.items():
            start = perf_counter()
            fitted = contextual_scores(raw, sites.coverage, mode)
            elapsed = perf_counter() - start
            row = {"cohort": cohort, "seed": family.seed, "method": name,
                   "scenario": family.scenario, "seconds": elapsed,
                   **site_metrics(fitted.scores, truth.truth, truth.conserved, thresholds[name])}
            if fitted.segments:
                predicted = tuple(s.stop for s in fitted.segments[:-1])
                precision, _, f1 = boundary_metrics(predicted, truth.boundaries)
                # A smooth truth has no discrete boundary targets; mark undefined.
                if family.scenario != "gradual":
                    row["boundary_f1"] = f1
                    row["boundary_f1_exact"] = boundary_metrics(predicted, truth.boundaries, 0)[-1]
                    row["false_boundaries"] = round(len(predicted) * (1 - precision))
                    row["extra_boundaries"] = max(0, len(predicted) - len(truth.boundaries))
                    row["missing_boundaries"] = max(0, len(truth.boundaries) - len(predicted))
                row["region_iou"] = segment_region_iou(fitted.segments, sites, truth.conserved, thresholds[name])
                row["segments"] = len(fitted.segments)
            rows.append(row)
    return rows, provenance


ARCHIVED_COHORT = "fresh_indelible"
ARCHIVED_RESULTS = RAW_RESULTS.parent / STUDY
ARCHIVED_INPUTS = PROJECT / "data" / "benchmark" / "fresh_inputs.zip"
ARCHIVED_METRICS = ("auprc", "spearman", "auroc", "scored_fraction")


def compare_archived_baselines(results, inputs=None):
    archived = results.resolve() == ARCHIVED_RESULTS
    if inputs is None:
        inputs = ARCHIVED_INPUTS if archived else results / "fresh_inputs.zip"
    settings = (load_study_settings() if archived
                else json.loads((results / "parameters.json").read_text(encoding="utf-8")))
    parameters = RVNEParameters(**settings["rvne"])
    rows = []
    with ZipFile(inputs) as archive:
        def table(name):
            if (results / name).is_file():
                return read_tsv(results / name)
            contents = (read_result(f"{STUDY}/{name}") if archived or inputs.resolve() == ARCHIVED_INPUTS
                        else archive.read(f"details/{name}"))
            text = contents.decode("utf-8")
            return list(csv.DictReader(StringIO(text), delimiter="\t"))

        recorded = {row["seed"]: row for row in table("families.tsv")
                    if row["cohort"] == ARCHIVED_COHORT and row["method"] == "v2"}
        fingerprints = {row["seed"]: row for row in table("inputs.tsv") if row["cohort"] == ARCHIVED_COHORT}
        if not recorded or fingerprints.keys() != recorded.keys():
            raise ValueError("Fresh family results and recorded inputs must contain the same seeds.")
        for seed, fingerprint in fingerprints.items():
            alignment = read_fasta(archive.read(f"{seed}/alignment.fasta").decode("ascii").splitlines())
            truth = list(csv.DictReader(StringIO(archive.read(f"{seed}/truth.tsv").decode("ascii")), delimiter="\t"))
            rates = np.array([float(site["rate"]) for site in truth])
            if ([int(site["position"]) for site in truth] != list(range(1, alignment.length + 1))
                    or sha256("\n".join(alignment.sequences).encode()).hexdigest() != fingerprint["alignment_sha256"]
                    or sha256(rates.tobytes()).hexdigest() != fingerprint["rates_sha256"]):
                raise ValueError(f"Archived alignment or truth differs from the recorded input for seed {seed}.")

            sites = site_profiles(alignment)
            design = np.array([float(site["conservation"]) for site in truth])
            labels = np.array([site["conserved"] == "1" for site in truth])
            scores = {
                "rvne": score_reference(sites, parameters) * sites.coverage,
                **named_baselines(sites, alignment),
            }
            for method, profile in scores.items():
                # Only threshold-independent metrics are exported.
                values = site_metrics(profile, design, labels, 0.)
                if (not np.array_equal(np.isfinite(profile), sites.valid)
                        or values["scored_fraction"] != float(recorded[seed]["scored_fraction"])):
                    raise ValueError(f"Scored columns for {method} differ from SCAW for seed {seed}.")
                rows.append({"method": method, "scenario": recorded[seed]["scenario"], **values})
    return [{"cohort": ARCHIVED_COHORT, **row} for row in summarize(rows, ARCHIVED_METRICS)]
