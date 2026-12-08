"""Time each method separately on the held-out Benchmark 1 and 2 alignments."""

import argparse
import csv
from datetime import datetime, timezone
from io import StringIO
import json
import os
from pathlib import Path
import platform
from statistics import median
from time import perf_counter_ns

import numpy as np

from baseline.column_wise_scoring import read_fasta
from baseline.existing_methods import RVNEParameters, site_profiles
from scaw_rvne.rvne_optimized import score_optimized
from scaw_rvne.scaw import context_from_settings, contextual_scores
from .benchmark1.run_expansion import DEFAULT_INPUTS
from .benchmark2.replay import load_verified_families, read_partition
from .scoring import BASELINE_IDS, named_baselines
from .storage import BENCHMARK, PROJECT, fingerprint, read_result, read_tsv, write_tsv


SUITES = {
    "benchmark1": "domain_retuning/synthetic_parameters/parameters.json",
    "benchmark2": "pfam_followup_parameter_grid/parameters_by_auprc.json",
}
METHODS = ("scaw_rvne", "rvne_shared", "rvne_retuned", *BASELINE_IDS)
MAX_GAP = 0.3


def test_alignments():
    archived = csv.DictReader(StringIO(read_result(
        "domain_retuning/synthetic_on_benchmark1/inputs.tsv").decode("utf-8-sig")), delimiter="\t")
    hashes = {row["dataset_id"]: row["fasta_sha256"] for row in archived
              if row["split"] == "test" and row["suite"] == "main"}
    synthetic = []
    for row in read_tsv(DEFAULT_INPUTS / "manifest.tsv"):
        if row["split"] != "test" or row["suite"] != "main":
            continue
        path = DEFAULT_INPUTS / row["fasta"]
        if fingerprint(path) != hashes[row["dataset_id"]]:
            raise ValueError(f"Benchmark 1 alignment differs from the archived run: {path}")
        with path.open(encoding="ascii") as handle:
            synthetic.append((row["dataset_id"], read_fasta(handle)))
    if {name for name, _ in synthetic} != hashes.keys():
        raise ValueError("Benchmark 1 timing requires all archived main test alignments")

    root = PROJECT / "data" / "benchmark2" / "mcsa_pfam" / "expanded_v3"
    _, test = read_partition(root, root / "benchmark2_split.json")
    real = [(case.metadata["family_id"], case.alignment) for case in load_verified_families(root, test)]
    return {"benchmark1": synthetic, "benchmark2": real}


def score(alignment, method, rvne, column, context):
    sites = site_profiles(alignment, MAX_GAP)
    if method in BASELINE_IDS:
        return named_baselines(sites, alignment, (method,))[method]
    raw = score_optimized(sites, column if method == "rvne_retuned" else rvne)
    if method == "scaw_rvne":
        return contextual_scores(raw, sites.coverage, "uniform", context,
                                 segment_aware=True, center_weighted=True).scores
    return raw * sites.coverage


def run(output, repeats):
    trials, summary = [], []
    settings = {suite: json.loads(read_result(path)) for suite, path in SUITES.items()}
    for suite, cases in test_alignments().items():
        print(f"Timing {suite}: {len(cases)} alignments, {len(METHODS)} methods", flush=True)
        saved = settings[suite]
        rvne = RVNEParameters(**saved["rvne"])
        column = RVNEParameters(**saved["column_rvne"])
        context = context_from_settings(saved["context"])
        by_method = {method: [] for method in METHODS}
        for index, (name, alignment) in enumerate(cases):
            samples = {method: [] for method in METHODS}
            for repeat in range(repeats + 1):
                offset = (index + repeat) % len(METHODS)
                for method in (*METHODS[offset:], *METHODS[:offset]):
                    start = perf_counter_ns()
                    values = score(alignment, method, rvne, column, context)
                    elapsed = (perf_counter_ns() - start) / 1e6
                    if repeat == 0:
                        if values.shape != (alignment.length,) or not np.isfinite(values).any():
                            raise ValueError(f"Invalid scoring output for {name} / {method}")
                        continue
                    samples[method].append(elapsed)
                    trials.append(dict(benchmark=suite, alignment=name, sequences=alignment.size,
                                       columns=alignment.length, method=method, repeat=repeat, ms=elapsed))
            for method, times in samples.items():
                by_method[method].append(median(times))
        for method, times in by_method.items():
            summary.append(dict(benchmark=suite, method=method, median_ms=median(times), alignments=len(times),
                                repeats=repeats))
    write_tsv(output / "scoring_by_alignment.tsv", trials)
    write_tsv(output / "scoring_summary.tsv", summary)
    metadata = dict(measured_at_utc=datetime.now(timezone.utc).isoformat(), python=platform.python_version(),
                    numpy=np.__version__, system=platform.platform(), processor=platform.processor(),
                    openblas_threads=os.environ.get("OPENBLAS_NUM_THREADS"), max_gap=MAX_GAP,
                    warmup_runs=1, repeats=repeats, parameter_members=SUITES,
                    scope="In-memory alignment to score vector, including sequence weighting and gap handling",
                    aggregation="Median across per-alignment medians")
    (output / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote timing results to {output}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=BENCHMARK / "result" / "runtime")
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    run(args.output, args.repeats)


if __name__ == "__main__":
    main()
