"""Score a protein alignment or run the real-protein alignment workflow."""

import argparse
from contextlib import nullcontext
import csv
from dataclasses import asdict, astuple, fields, replace
from itertools import chain
import json
from math import isfinite
from pathlib import Path
import sys
from typing import Sequence

from .msa import henikoff_weights, read_fasta
from .scoring_methods.column_wise_scoring import score_alignment


def _number(value: float) -> str:
    return f"{value:.12g}" if isfinite(value) else ""


def _write_table(path: Path | None, header: tuple[str, ...], rows) -> None:
    destination = nullcontext(sys.stdout) if path is None else path.open("w", encoding="utf-8", newline="")
    with destination as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _site_rows(raw, sites, fitted, params):
    for i, score in enumerate(raw):
        valid = sites.valid[i]
        segment_id = int(fitted.segment_id[i]) if fitted is not None else 0
        segment = fitted.segments[segment_id - 1] if segment_id else None
        estimate = fitted.estimates[i] if fitted is not None else score
        yield (i + 1, _number(score), _number(sites.coverage[i]), _number(estimate),
               _number(estimate * sites.coverage[i]),
               int(fitted.window_size[i]) if fitted is not None and valid else (1 if valid else ""),
               _number(fitted.variance[i]) if fitted is not None else "",
               _number(fitted.support[i]) if fitted is not None and valid else "",
               segment_id or "", segment.start + 1 if segment else "", segment.stop if segment else "",
               params.r, params.s1, params.s2)


def _segment_rows(fitted, lower: float | None, upper: float | None):
    for i, segment in enumerate(fitted.segments, 1):
        label = "unclassified"
        if lower is not None and upper is not None:
            label = "variable" if segment.mean < lower else "intermediate"
            if segment.mean >= upper:
                label = "conserved"
        yield (i, segment.start + 1, segment.stop, _number(segment.mean),
               _number(segment.variance), segment.valid_columns, label)


def score_rvne(
    argv: Sequence[str] | None = None,
    *,
    prog: str = "python -m baseline.cli score",
    default_input: Path | None = None,
    default_method: str = "rvne",
) -> int:
    import numpy as np

    from .scoring_methods.rvne import DEFAULT_PARAMETERS, RVNEParameters, score_reference, site_profiles
    from scaw_rvne.rvne_optimized import score_optimized
    from scaw_rvne.scaw import (
        METHODS, METHOD_VERSION, WINDOW_RADIUS, WeightedIntervals, context_from_settings,
        contextual_scores, noise_variance, segmentation_penalty,
    )

    parser = argparse.ArgumentParser(
        prog=prog,
        description="Write RVNE scores and optional SCAW-RVNE segment and settings files.",
    )
    input_help = "aligned protein FASTA"
    if default_input is not None:
        input_help += f" (default: bundled {default_input.name})"
    parser.add_argument("--input", type=Path, required=default_input is None,
                        default=default_input, help=input_help)
    parser.add_argument("--output", type=Path, help="site TSV, or stdout when omitted")
    parser.add_argument("--segments-output", type=Path, help="optional segment TSV")
    parser.add_argument("--settings-output", type=Path, help="optional JSON with effective parameters")
    parser.add_argument("--method", choices=("rvne", "rvne-optimized", *METHODS[:-1], "scaw-rvne"),
                        default=default_method, help="scoring method (default: %(default)s)")
    parser.add_argument("--settings", type=Path, help="frozen parameter JSON from the benchmark")
    for name in ("r", "s1", "s2"):
        parser.add_argument(f"--{name}", type=float)
    parser.add_argument("--max-gap", type=float, default=.3)
    parser.add_argument("--penalty-scale", type=float, help="multiplier of data-derived segmentation penalty")
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument("--segment-thresholds", type=float, nargs=2, metavar=("LOWER", "UPPER"))
    args = parser.parse_args(argv)
    lower, upper = args.segment_thresholds or (None, None)
    if lower is not None and (not np.isfinite([lower, upper]).all() or not lower < upper):
        parser.error("segment thresholds must be finite and strictly increasing")
    if (args.segments_output or args.segment_thresholds) and args.method not in ("segmentation", "scaw-rvne"):
        parser.error("segment export and thresholds require segmentation or scaw-rvne")
    paths = [path.resolve() for path in (args.input, args.settings, args.output,
                                       args.segments_output, args.settings_output) if path is not None]
    if len(set(paths)) != len(paths):
        parser.error("input, settings and output files must be distinct")
    try:
        settings = json.loads(args.settings.read_text(encoding="utf-8")) if args.settings else {}
        if not isinstance(settings, dict) or not isinstance(settings.get("context", {}), dict):
            raise ValueError("settings and context must be JSON objects")
        if settings.get("context_version", METHOD_VERSION) != METHOD_VERSION:
            raise ValueError("unsupported context_version; use SCAW v2 settings")
        params = replace(RVNEParameters(**settings.get("rvne", asdict(DEFAULT_PARAMETERS))),
                         **{key: getattr(args, key) for key in ("r", "s1", "s2")
                            if getattr(args, key) is not None})
        context_values = settings.get("context", {}).copy()
        if args.penalty_scale is not None:
            context_values["penalty_scale"] = args.penalty_scale
        context = context_from_settings(context_values)
        with args.input.open(encoding="utf-8-sig") as handle:
            sites = site_profiles(read_fasta(handle), args.max_gap)
        raw = (score_reference(sites, params) if args.method == "rvne" else
               score_optimized(sites, params, batch_size=args.batch_size))
        method = "scaw" if args.method == "scaw-rvne" else args.method
        fitted = contextual_scores(raw, sites.coverage, method, context) if method in METHODS else None
        _write_table(args.output,
                     ("position", "raw_rvne", "nongap_coverage", "local_estimate", "score", "window_size",
                      "local_variance", "window_support", "segment_id", "segment_start", "segment_end",
                      "r", "s1", "s2"),
                     _site_rows(raw, sites, fitted, params))
        if args.segments_output:
            _write_table(args.segments_output,
                         ("segment_id", "start", "end", "raw_mean", "variance", "valid_columns", "class"),
                         _segment_rows(fitted, lower, upper))
        if args.settings_output:
            effective = {"method": args.method, "rvne": asdict(params), "context": asdict(context),
                         "context_version": METHOD_VERSION,
                         "max_gap": args.max_gap, "batch_size": args.batch_size,
                         "segment_thresholds": args.segment_thresholds}
            if fitted is not None:
                intervals = WeightedIntervals(raw, sites.coverage)
                effective["context_derived"] = {
                    "window_radius": WINDOW_RADIUS if method != "segmentation" else None,
                    "center_weight": .5 if method == "scaw" else None,
                    "noise_variance": noise_variance(intervals),
                    "penalty": segmentation_penalty(intervals, context),
                    "scorable_columns": int(intervals.count[-1]),
                    "solver": "PELT" if method in ("scaw", "segmentation") else None,
                    "minimum_scorable_segment": 1,
                    "maximum_segment": None,
                }
            args.settings_output.write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")
    except (OSError, ValueError, TypeError, np.linalg.LinAlgError) as exc:
        parser.exit(2, f"error: {exc}\n")
    return 0


def _score_baselines(arguments: Sequence[str], *, positional_input: bool) -> int:
    parser = argparse.ArgumentParser(
        description="Write published baseline variability scores as a TSV.",
        prog="python -m baseline.cli" if positional_input else "python -m baseline.cli baselines",
        epilog="See also: score --help, baselines --help and real-data --help.",
    )
    if positional_input:
        parser.add_argument("input", type=Path, help="aligned protein FASTA file")
    else:
        parser.add_argument("--input", type=Path, required=True, help="aligned protein FASTA file")
    parser.add_argument("--output", type=Path, help="site TSV, or stdout when omitted")
    parser.add_argument("--weights", choices=("uniform", "henikoff"), default="uniform")
    parser.add_argument("--gap-penalty", type=float, default=0.0, help="coefficient for missing nongap coverage")
    parser.add_argument(
        "--reference-baselines", action="store_true", help="also score KL, JSD, BLOSUM62 SOP and adjusted entropy"
    )
    args = parser.parse_args(arguments)

    try:
        if args.output is not None and args.input.resolve() == args.output.resolve():
            parser.error("input and output files must be distinct")
        with args.input.open(encoding="utf-8-sig") as file:
            alignment = read_fasta(file)
        weights = henikoff_weights(alignment) if args.weights == "henikoff" else None
        scores = score_alignment(
            alignment,
            weights=weights,
            gap_penalty=args.gap_penalty,
            reference_baselines=args.reference_baselines,
        )
        first = next(scores)
        _write_table(args.output, tuple(field.name for field in fields(first)),
                     (astuple(site) for site in chain((first,), scores)))
    except (OSError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    arguments = sys.argv[1:] if argv is None else argv
    command = arguments[0] if arguments else None
    if command == "score":
        return score_rvne(arguments[1:])
    if command == "baselines":
        return _score_baselines(arguments[1:], positional_input=False)
    if command == "real-data":
        from msa_alignment.real_data import main as real_data_main

        return real_data_main(arguments[1:])
    return _score_baselines(arguments, positional_input=True)


if __name__ == "__main__":
    raise SystemExit(main())
