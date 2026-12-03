import csv
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

import numpy as np

from benchmark.rvne_evaluation import average_precision, boundary_metrics, comparator_profiles, correlations
from rvne.src.msa_conservation.cli import main
from rvne.src.msa_conservation.msa import Alignment
from rvne.src.msa_conservation.scoring.rvne import RVNEParameters, score_reference, site_profiles


class IntegrationTests(unittest.TestCase):
    def test_comparison_accepts_packed_and_loose_records(self):
        from benchmark.compare_scaw_baselines import COHORT, compare

        source = Path(__file__).resolve().parents[1] / "results" / "scaw_revision"
        packed = compare(source)
        with TemporaryDirectory() as root:
            folder = Path(root)
            for name in ("parameters.json", "fresh_inputs.zip"):
                (folder / name).write_bytes((source / name).read_bytes())
            with ZipFile(folder / "fresh_inputs.zip") as archive:
                for name in ("families.tsv", "inputs.tsv"):
                    (folder / name).write_bytes(archive.read(f"details/{name}"))
            self.assertEqual(compare(folder), packed)

            # Loose records take precedence, and fingerprints remain enforced.
            path = folder / "inputs.tsv"
            with path.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            next(row for row in rows if row["cohort"] == COHORT)["alignment_sha256"] = "invalid"
            with path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)
            with self.assertRaisesRegex(ValueError, "differs from the recorded input"):
                compare(folder)

    def test_constraint_benchmark_cli_without_pythonpath(self):
        process = subprocess.run(
            [sys.executable, "-B", "-m", "benchmark.run_benchmark",
             "--size", "8", "--length", "60", "--seed", "7",
             "--suite", "constraint", "--reference-baselines"],
            cwd=Path(__file__).resolve().parents[2],
            env={key: value for key, value in os.environ.items() if key != "PYTHONPATH"},
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(process.returncode, 0, process.stderr)
        rows = list(csv.DictReader(process.stdout.splitlines(), delimiter="\t"))
        self.assertEqual({row["method"] for row in rows}, {
            "entropy_variability", "kl_variability", "jsd_variability",
            "blosum62_sop_variability", "adjusted_entropy_variability",
        })
        for row in rows:
            for metric in ("auroc", "sensitivity", "specificity", "matched_pair_accuracy"):
                self.assertTrue(0 <= float(row[metric]) <= 1, (row["method"], metric))

    def test_comparison_runs_without_pythonpath(self):
        process = subprocess.run(
            [sys.executable, "-B", "-c",
             "from pathlib import Path; "
             "import benchmark.run_benchmark; "
             "from benchmark.compare_scaw_baselines import compare; "
             "compare(Path('benchmark/results/scaw_revision'))"],
            cwd=Path(__file__).resolve().parents[2],
            env={key: value for key, value in os.environ.items() if key != "PYTHONPATH"},
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(process.returncode, 0, process.stderr)

    def test_cli_writes_scores_and_segments(self):
        with TemporaryDirectory() as root:
            folder = Path(root)
            msa = folder / "tiny.fasta"
            msa.write_text(">a\nAARRRVA\n>b\nAARRRLA\n>c\nRAR--VA\n", encoding="utf-8")
            sites, segments = folder / "sites.tsv", folder / "segments.tsv"
            result = main(["score", "--input", str(msa), "--method", "scaw-rvne",
                           "--output", str(sites), "--segments-output", str(segments)])
            self.assertEqual(result, 0)
            with sites.open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 7)
            self.assertEqual(rows[3]["position"], "4")
            self.assertEqual(rows[3]["score"], "")
            self.assertEqual(rows[0]["r"], "0.8")
            with segments.open(newline="", encoding="utf-8") as handle:
                regions = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(regions[0]["start"], "1")
            self.assertEqual(regions[-1]["end"], "7")

    def test_evaluation_ties_and_boundary_matching(self):
        scores = np.array([3., 3., 2., 1.])
        self.assertAlmostEqual(correlations(scores, scores, rank=True), 1.)
        self.assertAlmostEqual(average_precision(scores, np.array([True, False, True, False])),
                               (.5 + 2/3) / 2)
        self.assertEqual(boundary_metrics((10, 11, 22), (11, 20)), (2/3, 1., .8))

    def test_comparator_consensus_coverage_and_kl_equivalence(self):
        alignment = Alignment(("a", "b", "c", "d"),
                              ("AAA-AXAA", "ASV-RXA-", "ATAAAZAA", "ATAAA-AA"))
        sites = site_profiles(alignment)
        scores = comparator_profiles(sites, alignment)
        np.testing.assert_allclose(scores["ClustalW consensus"], [3, 2, 1, np.nan, 0, np.nan, 3, 0])
        expected_kl = score_reference(sites, RVNEParameters(1, 0, 0)) * sites.coverage
        np.testing.assert_allclose(scores["KL"], expected_kl * np.log2(20), atol=1e-12)

    def test_al2co_variance_uses_pooled_unweighted_frequencies(self):
        alignment = Alignment(("a", "b", "c", "d"), ("AS", "AS", "AS", "T-"))
        scores = comparator_profiles(site_profiles(alignment), alignment)
        pooled = np.array([3, 3, 1]) / 7
        expected = np.square(np.array([[.75, 0, .25], [0, 1, 0]]) - pooled).sum(axis=1)
        np.testing.assert_allclose(scores["AL2CO variance"], expected * [1, .75])
