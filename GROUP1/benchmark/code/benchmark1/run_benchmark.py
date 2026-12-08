"""Score separate calibration and test alignments in two controlled synthetic suites."""

import argparse
import csv
import sys
from dataclasses import dataclass
from math import expm1, isfinite
from pathlib import Path
from random import Random
from time import perf_counter

from baseline.column_wise_scoring import Alignment
from baseline.existing_methods import score_alignment

from ..metrics import matched_pair_accuracy, roc_auc, select_threshold, sensitivity_specificity, spearman
from ..storage import RUNS, STUDY, write_tsv


METHODS = ("entropy_variability",)
REFERENCE_METHODS = ("kl_variability", "jsd_variability", "blosum62_sop_variability", "adjusted_entropy_variability")


# Low, intermediate, and high mutation rates in consecutive alignment regions.
REGION_RATES = (0.05, 0.25, 1.0)
RESIDUE_CLASSES = ("AVLIM", "FWY", "STNQ", "KR", "DE")
MATCHED_SITE_RATE = 1.0


@dataclass(frozen=True)
class SyntheticAlignment:
    alignment: Alignment
    site_rates: tuple[float, ...]
    variable_sites: tuple[bool, ...]


def generate_alignment(
    *, size: int, length: int, divergence: float, seed: int, work_dir: Path | None = None
) -> SyntheticAlignment:
    """Use INDELible for the original three-block rate comparison."""
    if size < 2 or length < 3:
        raise ValueError("synthetic alignments need at least two sequences and three sites")
    from data_generation.rvne_simulation import simulate, write_simulation

    rates = tuple(REGION_RATES[i * len(REGION_RATES) // length] for i in range(length))
    simulation = simulate(size=size, length=length, divergence=divergence, seed=seed,
                          ancestral_rates=rates, work_dir=work_dir)
    if work_dir is not None:
        write_simulation(simulation, work_dir / "aligned.fasta", work_dir / "truth.tsv", work_dir)
    return SyntheticAlignment(simulation.alignment, tuple(simulation.rates),
                              tuple(simulation.rates == REGION_RATES[-1]))


def generate_constraint_alignment(
    *, size: int, length: int, divergence: float, seed: int
) -> SyntheticAlignment:
    """Construct matched controls with equal mutation counts for both residue classes."""
    if size < 2 or length < 2 or length % 2:
        raise ValueError("the constraint suite needs at least two sequences and an even length")
    if not isfinite(divergence) or divergence < 0:
        raise ValueError("divergence must be finite and nonnegative")
    rng = Random(seed)
    probability = -expm1(-divergence * MATCHED_SITE_RATE)
    rows = [[] for _ in range(size)]
    labels = []
    for _ in range(length // 2):
        group = rng.choice(RESIDUE_CLASSES)
        ancestral, preserved = rng.sample(group, 2)
        broken = rng.choice("".join(other for other in RESIDUE_CLASSES if other != group))
        crossed_first = rng.choice((False, True))
        replacements = (broken, preserved) if crossed_first else (preserved, broken)
        labels.extend((crossed_first, not crossed_first))
        for row in rows:
            pair = replacements if rng.random() < probability else (ancestral, ancestral)
            row.extend(pair)

    ids = tuple(f"seq{i + 1}" for i in range(size))
    return SyntheticAlignment(
        alignment=Alignment(ids, tuple("".join(row) for row in rows)),
        site_rates=(MATCHED_SITE_RATE,) * length,
        variable_sites=tuple(labels),
    )


def _score_columns(
    dataset: SyntheticAlignment,
    methods: tuple[str, ...],
    *,
    include_references: bool,
) -> tuple[list[float], ...]:
    columns = tuple([] for _ in methods)
    for site in score_alignment(dataset.alignment, reference_baselines=include_references):
        for column, method in zip(columns, methods):
            value = getattr(site, method)
            if value is None:
                raise ValueError(f"synthetic site {site.position} has no score")
            column.append(value)
    return columns


def archive_cli(argv):
    from .synthetic import ARCHIVED_RESULTS, compare_archived_baselines

    parser = argparse.ArgumentParser(description="Score the archived SCAW inputs with column baselines.")
    parser.add_argument("--results", type=Path, default=ARCHIVED_RESULTS)
    parser.add_argument("--inputs", type=Path, help="override the fresh benchmark input ZIP")
    parser.add_argument("--output", type=Path, help="override the baseline summary TSV path")
    args = parser.parse_args(argv)
    folder = RUNS / STUDY if args.results.resolve() == ARCHIVED_RESULTS else args.results
    output = args.output or folder / "baseline_summary.tsv"
    write_tsv(output, compare_archived_baselines(args.results, args.inputs))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "archive":
        return archive_cli(argv[1:])
    parser = argparse.ArgumentParser(description=__doc__, epilog="Use 'archive --help' for archive options.")
    parser.add_argument("--size", type=int, default=64, help="number of sequences per alignment")
    parser.add_argument("--length", type=int, default=300, help="number of ancestral sites")
    parser.add_argument("--divergence", type=float, default=0.8)
    parser.add_argument("--seed", type=int, default=1, help="calibration seed (test uses seed + 1)")
    parser.add_argument("--suite", choices=("rate", "constraint"), default="rate")
    parser.add_argument("--data-output", type=Path, help="new directory for evolutionary inputs and metadata")
    parser.add_argument(
        "--reference-baselines", action="store_true", help="compare KL, JSD, BLOSUM62 SOP and adjusted entropy"
    )
    args = parser.parse_args(argv)

    parameters = dict(size=args.size, length=args.length, divergence=args.divergence)
    constraint = args.suite == "constraint"
    if args.data_output and (constraint or args.data_output.exists()):
        parser.error("--data-output must be a new directory for the INDELible rate suite")
    generator = generate_constraint_alignment if constraint else generate_alignment
    methods = METHODS + REFERENCE_METHODS if args.reference_baselines else METHODS
    try:
        calibration_output = {"work_dir": args.data_output / "calibration"} if args.data_output else {}
        test_output = {"work_dir": args.data_output / "test"} if args.data_output else {}
        calibration = generator(**parameters, seed=args.seed, **calibration_output)
        test = generator(**parameters, seed=args.seed + 1, **test_output)
        calibration_scores = _score_columns(calibration, methods, include_references=args.reference_baselines)
        start = perf_counter()
        test_scores = _score_columns(test, methods, include_references=args.reference_baselines)
        elapsed = perf_counter() - start
    except (OSError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    header = ("method", "spearman", "auroc", "sensitivity", "specificity", "threshold")
    if constraint:
        header += ("matched_pair_accuracy",)
    writer.writerow(header)
    truth = test.variable_sites if constraint else test.site_rates
    for method, fitted, observed in zip(methods, calibration_scores, test_scores):
        threshold = select_threshold(fitted, calibration.variable_sites)
        sens, spec = sensitivity_specificity(observed, test.variable_sites, threshold)
        row = (
            method, spearman(observed, truth), roc_auc(observed, test.variable_sites),
            sens, spec, threshold,
        )
        if constraint:
            row += (matched_pair_accuracy(observed, test.variable_sites),)
        writer.writerow(row)
    print(f"Test scoring time for {len(methods)} methods: {elapsed:.4f} s", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
