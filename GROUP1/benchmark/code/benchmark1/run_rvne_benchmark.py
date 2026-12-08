"""Run benchmark evaluations on generated RVNE inputs or prepared alignments, or replay the SCAW revision."""

import argparse
from collections import defaultdict
from collections.abc import Callable
from dataclasses import asdict
from functools import partial
from itertools import product
import json
from pathlib import Path
import platform
from shutil import make_archive
from statistics import median, stdev
from time import perf_counter
import tracemalloc

import numpy as np

from baseline.existing_methods import RVNEParameters, paper_parameter_grid, score_reference, site_profiles
from data_generation.indelible import Options, find_executable
from data_generation.rvne_simulation import SCENARIOS, simulate, write_simulation
from scaw_rvne import scaw
from scaw_rvne.rvne_optimized import score_grid, score_optimized
from scaw_rvne.scaw import ContextParameters, context_from_settings, contextual_scores

from ..metrics import select_threshold
from ..scoring import comparator_profiles
from ..storage import fingerprint, load_study_settings, write_tsv
from .synthetic import (
    METRICS, SCAW_METRICS, Family, boundary_metrics, calibrate_scaw, correlations, evaluate_scaw,
    load_manifests, rate_pair_auc, region_iou, segment_region_iou, site_metrics, summarize,
)


BASE_SPECS = tuple({"scenario": name} for name in SCENARIOS)
VALIDATION = (201, 202, 203)
HELD_OUT = (301, 302, 303, 304)
CONTEXT_METHODS = {"E2": "uniform", "E3": "gaussian",
                   "E5": "segmentation", "E6": "scaw"}
SWEEPS = (
    *({"size": n} for n in (20, 100, 500)),
    *({"length": length} for length in (100, 500, 1000, 5000)),
    *({"divergence": d} for d in (.25, 1.4)),
    *({"scenario": "motifs", "motif_length": n} for n in (3, 12)),
    *({"variable_fraction": p} for p in (.2, .6, .8)),
    *({"scenario": "indels", "gaps": p} for p in (.1, .3, .5)),
    *({"scenario": "redundant", "redundancy": p} for p in (.3, .85)),
)


DIAGNOSTICS = (
    "variable_recall", "variable_specificity", "variable_site_iou", "false_boundaries",
    "auroc_low_vs_medium", "auroc_medium_vs_high", "medium_as_variable", "high_as_variable",
)
PATTERN_SETTINGS = {
    "A": "divergence", "B": "variable_fraction", "C": "motif_length", "D": "variable_fraction",
}


def families(specs: tuple[dict, ...], seed_groups: tuple[int, ...], generate=simulate) -> list[Family]:
    """Generate independent alignments with unique RNG seeds within a split."""
    result = []
    for group, (index, spec) in product(seed_groups, enumerate(specs)):
        seed = group * 100 + index
        sim = generate(seed=seed, **spec)
        name = spec.get("scenario", "blocks")
        result.append(Family(seed, name, spec, sim, site_profiles(sim.alignment)))
    return result


def methods(family: Family, retuned: RVNEParameters, context: ContextParameters) -> dict:
    """Get one held-out score profile and optional segmentation per method."""
    sites = family.sites
    reference = score_reference(sites)
    raw = score_optimized(sites)
    tuned = score_optimized(sites, retuned)
    result = {"E0": (reference * sites.coverage, None), "E1": (raw * sites.coverage, None),
              "E7": (tuned * sites.coverage, None)}
    for label, method in CONTEXT_METHODS.items():
        fitted = contextual_scores(raw, sites.coverage, method)
        result[label] = fitted.scores, fitted
    fitted = contextual_scores(tuned, sites.coverage, "scaw", context)
    result["E8"] = fitted.scores, fitted
    result.update({label: (scores, None) for label, scores in
                   comparator_profiles(sites, family.truth.alignment).items()})
    return result


def calibration_thresholds(validation: list[Family], params: RVNEParameters,
                           context: ContextParameters) -> dict[str, float]:
    """Learn each binary decision threshold on validation scores only."""
    scores, labels = defaultdict(list), []
    for family in validation:
        valid = family.sites.valid
        labels.extend(family.truth.conserved[valid].tolist())
        for name, (prediction, _) in methods(family, params, context).items():
            scores[name].extend(np.round(prediction[valid], 12).tolist())
    return {name: select_threshold(values, labels) for name, values in scores.items()}


def evaluation_rows(inputs: list[Family], params: RVNEParameters,
                    context: ContextParameters, thresholds: dict[str, float], *,
                    diagnostics: Callable[[Family, np.ndarray, float, dict], dict[str, float]] | None = None,
                    ) -> list[dict]:
    """Summarize each independent test family before group aggregation."""
    rows = []
    for family in inputs:
        truth = family.truth
        for name, (scores, fitted) in methods(family, params, context).items():
            measures = site_metrics(scores, truth.truth, truth.conserved, thresholds[name])
            binary_reason = ""
            if not np.isfinite(measures["auroc"]):
                labels = truth.conserved[np.isfinite(scores)]
                if not labels.size:
                    binary_reason = "no finite site scores"
                elif not truth.conserved.any() or truth.conserved.all():
                    binary_reason = "designed truth contains one class"
                else:
                    binary_reason = "finite site scores cover only one designed class"
            row = {"method": name, "seed": family.seed, "scenario": family.scenario,
                   "N": truth.alignment.size, "L": truth.alignment.length,
                   "settings": json.dumps(family.settings, sort_keys=True),
                   "binary_metrics_reason": binary_reason, **measures}
            valid = family.sites.valid
            if fitted is not None:
                widths = fitted.window_size[valid]
                row["median_window"] = float(np.median(widths)) if widths.size else float("nan")
                row["singleton_fraction"] = float(np.mean(widths == 1)) if widths.size else float("nan")
            if name in ("E5", "E6", "E8"):
                segments = fitted.segments
                predicted = tuple(s.stop for s in segments[:-1])
                lengths = [s.stop - s.start for s in segments]
                overlap = segment_region_iou(segments, family.sites, truth.conserved, thresholds[name])
                row.update(region_iou=overlap, segments=len(segments), segment_lengths=",".join(map(str, lengths)))
                if truth.boundaries:
                    precision, recall, f1 = boundary_metrics(predicted, truth.boundaries)
                    row.update(boundary_precision=precision, boundary_recall=recall, boundary_f1=f1)
            if diagnostics is not None:
                row.update(diagnostics(family, scores, thresholds[name], row))
            rows.append(row)
    return rows


def measure_seconds(function, repeats):
    function()
    elapsed = []
    for _ in range(repeats):
        start = perf_counter()
        function()
        elapsed.append(perf_counter() - start)
    return elapsed


def timed(function, repeats: int) -> dict:
    """Measure wall time separately from Python/NumPy traced allocation peak."""
    elapsed = measure_seconds(function, repeats)
    tracemalloc.start()
    try:
        function()
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    return {"median_seconds": median(elapsed), "sd_seconds": stdev(elapsed),
            "peak_traced_bytes": peak, "repeats": repeats}


def runtime_rows(repeats: int, generate=simulate) -> list[dict]:
    rows = []
    for size, length in ((20, 100), (50, 100), (100, 100), (500, 100),
                         (50, 500), (50, 1000), (50, 5000)):
        alignment = generate(size=size, length=length, seed=90100 + size + length).alignment
        sites = site_profiles(alignment)
        raw, optimized = score_reference(sites), score_optimized(sites)
        error = abs(raw - optimized)
        rows.append(dict(N=size, L=length, stage="equivalence", max_abs=float(error.max()),
                         mean_abs=float(error.mean()), spearman=float(correlations(raw, optimized, rank=True))))
        raw_reference = timed(lambda: score_reference(sites), repeats)
        fast = timed(lambda: score_optimized(sites), repeats)
        rows.extend([
            dict(N=size, L=length, stage="profiles", **timed(lambda: site_profiles(alignment), repeats)),
            dict(N=size, L=length, stage="reference", **raw_reference),
            dict(N=size, L=length, stage="optimized", **fast,
                 speedup=raw_reference["median_seconds"] / fast["median_seconds"]),
            dict(N=size, L=length, stage="context", **timed(
                lambda: contextual_scores(optimized, sites.coverage, "scaw"), repeats)),
        ])
    for length in (100, 500, 1000, 5000):
        sites = site_profiles(generate(length=length, seed=90200 + length).alignment)
        grid = paper_parameter_grid()
        rows.append(dict(N=50, L=length, stage="grid_1331",
                         **timed(lambda: score_grid(sites, grid), repeats)))
    return rows


def pattern_diagnostics(family: Family, scores: np.ndarray, threshold: float, row: dict) -> dict:
    """Report variable-site metrics and distinguish the adjacent rates in D."""
    valid = np.isfinite(scores)
    rounded = np.round(scores, 12)
    variable = rounded < threshold
    extra = {
        "variable_recall": row["specificity"],
        "variable_specificity": row["sensitivity"],
        "variable_site_iou": region_iou(variable, ~family.truth.conserved, valid),
    }
    if not family.truth.boundaries and "segments" in row:
        extra["false_boundaries"] = max(0, row["segments"] - 1)
    if family.scenario == "D":
        low, medium, high = np.unique(family.truth.rates)
        scores_valid, rates_valid = rounded[valid], family.truth.rates[valid]
        extra["auroc_low_vs_medium"] = rate_pair_auc(scores_valid, rates_valid, positive_rate=low, negative_rate=medium)
        extra["auroc_medium_vs_high"] = rate_pair_auc(scores_valid, rates_valid, positive_rate=medium, negative_rate=high)
        for metric, rate in (("medium_as_variable", medium), ("high_as_variable", high)):
            selected = valid & (family.truth.rates == rate)
            extra[metric] = float(np.mean(variable[selected])) if selected.any() else float("nan")
    return extra


def setting_summaries(rows: list[dict]) -> list[dict]:
    settings = []
    for row in rows:
        entry = json.loads(row["settings"])
        name = PATTERN_SETTINGS[row["scenario"]]
        settings.append({**row, "scenario": f"{row['scenario']} {name}={entry[name]}"})
    return [row for row in summarize(settings, METRICS + DIAGNOSTICS) if row["scenario"] != "all"]


def run_generated(args, selected, rvne, context):
    executable = find_executable()
    raw_root = args.output / "simulated_inputs"
    if raw_root.exists():
        raise ValueError(f"use a new output directory; generated inputs already exist at {raw_root}")

    def generate(*, seed, size=50, length=240, model="WAG", **settings):
        directory = raw_root / f"{seed}_{size}x{length}"
        simulation = simulate(seed=seed, size=size, length=length, executable=executable,
                              options=Options(model=model), work_dir=directory, **settings)
        write_simulation(simulation, directory / "aligned.fasta", directory / "truth.tsv", directory)
        return simulation

    args.output.mkdir(parents=True, exist_ok=True)
    validation = families(BASE_SPECS, VALIDATION, generate)
    thresholds = calibration_thresholds(validation, rvne, context)
    # Recalibrate after an algorithm revision; never reuse v1 decision thresholds.
    selected["thresholds"] = thresholds
    selected["validation_seed_groups"] = VALIDATION
    selected["test_seed_groups"] = HELD_OUT
    selected["python"] = platform.python_version()
    selected["numpy"] = np.__version__
    selected["simulator"] = "INDELible 1.03"
    (args.output / "parameters.json").write_text(
        json.dumps(selected, allow_nan=False, indent=2) + "\n", encoding="utf-8")
    rows = evaluation_rows(families(BASE_SPECS, HELD_OUT, generate), rvne, context, thresholds)
    write_tsv(args.output / "test_families.tsv", rows)
    write_tsv(args.output / "test_summary.tsv", summarize(rows))
    if args.sweep:
        specs = (*SWEEPS, {"model": "JTT"}, {"model": "LG"})
        rows = evaluation_rows(families(specs, (401, 402, 403), generate),
                               rvne, context, thresholds)
        write_tsv(args.output / "sweep_families.tsv", rows)
        write_tsv(args.output / "sweep_summary.tsv", summarize(rows))
    write_tsv(args.output / "runtime.tsv", runtime_rows(args.repeats, generate))
    print(f"Wrote benchmark outputs to {args.output}")


def run_manifests(args, selected, rvne, context):
    inputs = load_manifests(args.manifest)
    rows = evaluation_rows(inputs, rvne, context, selected["thresholds"], diagnostics=pattern_diagnostics)
    args.output.mkdir(parents=True)
    for name, table in (("families", rows), ("summary", summarize(rows, METRICS + DIAGNOSTICS)),
                        ("settings_summary", setting_summaries(rows))):
        write_tsv(args.output / f"{name}.tsv", table)
    metadata = {
        "manifests": [path.as_posix() for path in args.manifest],
        "parameters": args.parameters.as_posix(),
        "parameters_sha256": fingerprint(args.parameters),
        "family_count": len(inputs),
        "method_count": len({row["method"] for row in rows}),
        "python": platform.python_version(),
        "numpy": np.__version__,
    }
    (args.output / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Scored {metadata['family_count']} families with {metadata['method_count']} methods in {args.output}")


def fresh_families(root, generate):
    specs = (("conserved", 3, 0.), ("conserved-variable-blocks", 3, 0.),
             ("single-motif", 3, 0.), ("single-motif", 5, 0.),
             ("three-rate-blocks", 3, 0.), ("three-rate-blocks", 3, .03))
    inputs = []
    for first_seed in (81101, 81201):
        for seed, (scenario, motif, indel) in enumerate(specs, first_seed):
            folder = root / str(seed)
            simulation = generate(seed=seed, size=20, length=120, scenario=scenario,
                                  motif_length=motif, work_dir=folder,
                                  options=Options(insertion_rate=indel, deletion_rate=indel))
            write_simulation(simulation, folder / "alignment.fasta", folder / "truth.tsv", folder)
            inputs.append(Family(seed, scenario, {"motif_length": motif, "indel_rate": indel},
                                 simulation, site_profiles(simulation.alignment)))
    return inputs


def run_revision(args):
    settings = load_study_settings()
    rvne = RVNEParameters(**settings["rvne"])
    generate = partial(simulate, executable=find_executable())
    supplemental = load_manifests(args.manifest)
    args.output.mkdir(parents=True)
    thresholds, sensitivity = calibrate_scaw(families(BASE_SPECS, VALIDATION, generate), rvne)
    parameters = {"context_version": scaw.METHOD_VERSION, "rvne": asdict(rvne),
                  "context": asdict(ContextParameters()), "thresholds": thresholds,
                  "default_selection": "c=1, radius=3, center=0.5 fixed before test evaluation",
                  "rvne_source": settings["rvne_source"],
                  "threshold_source": "24 INDELible 1.03 validation families; calibrated per method",
                  "implementation_sha256": fingerprint(Path(scaw.__file__)),
                  "runner_sha256": fingerprint(Path(__file__)),
                  "python": platform.python_version(), "numpy": np.__version__}
    (args.output / "parameters.json").write_text(json.dumps(parameters, indent=2) + "\n", encoding="utf-8")
    write_tsv(args.output / "validation_sensitivity.tsv", sensitivity)
    write_tsv(args.output / "validation_summary.tsv", summarize(sensitivity, SCAW_METRICS))
    cohorts = {"indelible_core": families(BASE_SPECS, HELD_OUT, generate)}
    if supplemental:
        cohorts["indelible_supplemental"] = supplemental
    if args.fresh_indelible:
        cohorts["fresh_indelible"] = fresh_families(args.output / "fresh_inputs", generate)
    all_rows, provenance, summaries = [], [], []
    for cohort, inputs in cohorts.items():
        rows, origin = evaluate_scaw(inputs, cohort, rvne, thresholds)
        all_rows.extend(rows)
        provenance.extend(origin)
        summaries.extend({"cohort": cohort, **row} for row in summarize(rows, SCAW_METRICS))
    for name, table in (("families", all_rows), ("summary", summaries), ("inputs", provenance)):
        write_tsv(args.output / f"{name}.tsv", table)

    runtime = []
    rng = np.random.default_rng(912)
    for length in (240, 1000, 5000):
        raw = np.repeat([.2, .7, .3, 1.], (length + 3) // 4)[:length]
        raw = raw + rng.normal(0, .03, length)
        coverage = np.ones(length)

        def fit():
            return contextual_scores(raw, coverage, "scaw")

        elapsed = measure_seconds(fit, 3)
        runtime.append({"method": "v2", "columns": length, "repeats": 3,
                        "median_seconds": float(np.median(elapsed))})
    write_tsv(args.output / "runtime.tsv", runtime)
    if args.fresh_indelible:
        make_archive(str(args.output / "fresh_inputs"), "zip", args.output / "fresh_inputs")
    print(json.dumps({"families": {key: len(value) for key, value in cohorts.items()},
                      "output": str(args.output)}, indent=2))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--parameters", type=Path, help="frozen RVNE/context settings")
    parser.add_argument("--manifest", type=Path, action="append", default=[],
                        help="evaluate prepared alignments, or add a cohort in revision mode (repeatable)")
    parser.add_argument("--scaw-revision", action="store_true", help="replay the archived SCAW ablation study")
    parser.add_argument("--fresh-indelible", action="store_true", help="include the 12 dedicated revision cases")
    parser.add_argument("--repeats", type=int, help="timing repeats for generated RVNE inputs (default: 3)")
    parser.add_argument("--sweep", action="store_true", help="include held-out RVNE one-factor sweeps")
    args = parser.parse_args()
    if args.fresh_indelible and not args.scaw_revision:
        parser.error("--fresh-indelible requires --scaw-revision")
    if (args.manifest or args.scaw_revision) and (args.sweep or args.repeats is not None):
        parser.error("--sweep and --repeats require generated RVNE inputs")
    if args.scaw_revision and args.parameters:
        parser.error("--scaw-revision uses the archived settings")
    if not args.scaw_revision and args.parameters is None:
        parser.error("--parameters is required for RVNE runs")
    args.repeats = 3 if args.repeats is None else args.repeats
    if args.repeats < 2:
        parser.error("at least two timing repeats are required")
    try:
        if args.scaw_revision:
            run_revision(args)
        else:
            selected = json.loads(args.parameters.read_text(encoding="utf-8"))
            rvne = RVNEParameters(**selected["rvne"])
            context = context_from_settings(selected["context"])
            run = run_manifests if args.manifest else run_generated
            run(args, selected, rvne, context)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(2, f"error: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
