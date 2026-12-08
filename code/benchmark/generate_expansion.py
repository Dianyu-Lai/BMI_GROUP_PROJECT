"""Generate family-disjoint benchmark inputs with the existing INDELible simulator."""

import argparse
from dataclasses import replace
from pathlib import Path

from data_generation.indelible import Options, find_executable
from data_generation.rvne_simulation import DEFAULT_LENGTH, DEFAULT_SIZE, Region, simulate, write_simulation
from data_generation.suites import D_GAP_TARGETS
from .run_rvne_benchmark import write_tsv


ROOT = Path(__file__).resolve().parents[1]
VERSION = "scaw_expansion_v1"
DEFAULT_INPUTS = ROOT / "data" / "benchmark" / VERSION
SUITES = ("main", "motif", "indel", "mutation")
MOTIF_LENGTHS = (3, 5, 8)
GAP_REGIMES = dict(zip(("low", "medium", "high"), D_GAP_TARGETS))
GAP_PILOT_SEED = 76543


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_INPUTS)
    parser.add_argument("--validation-families", type=int, default=6)
    parser.add_argument("--test-families", type=int, default=12)
    parser.add_argument("--replicates", type=int, default=2)
    parser.add_argument("--size", type=int, default=DEFAULT_SIZE)
    parser.add_argument("--length", type=int, default=DEFAULT_LENGTH)
    parser.add_argument("--indelible-bin", type=Path)
    args = parser.parse_args()
    try:
        count = generate(args.output, validation=args.validation_families, test=args.test_families,
                         replicates=args.replicates, size=args.size, length=args.length,
                         executable=find_executable(args.indelible_bin))
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(2, f"error: {error}\n")
    print(f"Generated {count} alignments in {args.output}")


if __name__ == "__main__":
    main()
