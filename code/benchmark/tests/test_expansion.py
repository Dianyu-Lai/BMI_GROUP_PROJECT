import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from baseline.scoring_methods.rvne import DEFAULT_PARAMETERS, RVNEParameters
from benchmark.generate_expansion import design
from benchmark.paired_statistics import bootstrap_interval, paired_rows
from benchmark.run_expansion import (
    DEFAULT_SETTINGS, FACTORIAL, METHODS, calibrate, load_inputs, load_settings, motif_metrics,
    rate_metrics, score_methods,
)
from scaw_rvne.scaw import ContextParameters, contextual_scores


class ExpansionTests(unittest.TestCase):
    def test_settings_and_shared_retuned_profile(self):
        saved = json.loads(DEFAULT_SETTINGS.read_text(encoding="utf-8"))
        retuned, context, _ = load_settings(DEFAULT_SETTINGS)
        self.assertEqual(retuned, RVNEParameters(**saved["rvne"]))
        self.assertEqual(DEFAULT_PARAMETERS, RVNEParameters(.8, .8, .8))
        paper = np.array([.2, .5, .1])
        raw = np.array([.4, .3, .9])
        sites = SimpleNamespace(coverage=np.array([1., .8, .7]))
        with patch("benchmark.run_expansion.score_optimized", side_effect=[raw, paper]) as score:
            profiles = score_methods(sites, retuned, context)
        self.assertEqual([call.args[1] for call in score.call_args_list], [retuned, DEFAULT_PARAMETERS])
        self.assertEqual(tuple(profiles), METHODS)
        np.testing.assert_allclose(profiles["paper"], paper * sites.coverage)
        np.testing.assert_allclose(profiles["retuned"], raw * sites.coverage)
        for name, (segmented, weighted) in FACTORIAL.items():
            expected = contextual_scores(raw, sites.coverage, "scaw", context,
                                         segment_aware=segmented, center_weighted=weighted).scores
            np.testing.assert_allclose(profiles[name], expected)

    def test_column_retuning_preserves_the_scaw_ablation_backbone(self):
        sites = SimpleNamespace(coverage=np.array([1., .8, .7]))
        retuned, context, _ = load_settings(DEFAULT_SETTINGS)
        independent = RVNEParameters(.1, .7, .5)
        raw = np.array([.4, .3, .9])
        paper = np.array([.2, .5, .1])
        column = np.array([.1, .7, .3])
        with patch("benchmark.run_expansion.score_optimized", side_effect=[raw, paper, column]) as score:
            profiles = score_methods(sites, retuned, context, column_parameters=independent)
        self.assertEqual([call.args[1] for call in score.call_args_list], [retuned, DEFAULT_PARAMETERS, independent])
        np.testing.assert_allclose(profiles["retuned"], column * sites.coverage)
        np.testing.assert_allclose(profiles["column_shared"], raw * sites.coverage)
        np.testing.assert_allclose(profiles["D"], contextual_scores(raw, sites.coverage, "scaw", context).scores)

    def test_design_and_motif_iou(self):
        conditions = list(design(1))
        self.assertEqual([spec["motif_length"] for suite, _, spec in conditions if suite == "motif"], [3, 5, 8])
        self.assertEqual([level for suite, level, _ in conditions if suite == "indel"], ["low", "medium", "high"])
        metrics = motif_metrics(np.array([.9, np.nan, .7, .1]), np.array([True, True, False, False]), .5)
        self.assertAlmostEqual(metrics["motif_iou"], 1 / 3)
        self.assertEqual(metrics["motif_recall"], .5)

    def test_mutation_orientation_and_undefined_comparisons(self):
        rates = np.array([.06, .06, .32, .32, 1., 1.])
        metrics = rate_metrics(np.array([.9, .8, .6, .5, .3, .2]), rates)
        self.assertGreater(metrics["rate_spearman"], .95)
        for name in ("auroc_low_medium", "auroc_medium_high", "auroc_low_high"):
            self.assertEqual(metrics[name], 1.)
        metrics = rate_metrics(np.array([.9, .8, np.nan, np.nan, .9, .8]), rates)
        self.assertEqual(metrics["auroc_low_high"], .5)
        self.assertTrue(np.isnan(metrics["auroc_medium_high"]))

    def test_validation_only_per_method(self):
        validation = SimpleNamespace(sites=SimpleNamespace(valid=np.ones(4, dtype=bool)),
                                     truth=SimpleNamespace(conserved=np.array([False, False, True, True])))
        inputs = [(dict(split="test", suite="main"), object()), (dict(split="validation", suite="main"), validation)]
        with patch("benchmark.run_expansion.score_methods", return_value={"paper": np.array([.1, .2, .8, .9]),
                    "retuned": np.array([.2, .4, .6, .7])}) as score:
            thresholds = calibrate(inputs, DEFAULT_PARAMETERS, ContextParameters())
        score.assert_called_once()
        self.assertEqual(thresholds, {("main", "paper"): .8, ("main", "retuned"): .6})

    def test_family_overlap_is_rejected(self):
        with TemporaryDirectory() as directory:
            manifest = Path(directory) / "manifest.tsv"
            fasta = manifest.with_name("msa.fasta")
            fasta.write_text(">a\nAA\n>b\nAC\n", encoding="ascii")
            manifest.with_name("truth.tsv").write_text(
                "position\trate\tconservation\tconserved\tboundary_before\n1\t.06\t.9\t1\t0\n2\t1\t.5\t0\t1\n",
                encoding="ascii")
            with manifest.open("w", encoding="ascii", newline="") as handle:
                output = csv.writer(handle, delimiter="\t")
                output.writerow("dataset_id family_id replicate_id split suite condition seed size length fasta truth".split())
                output.writerow(("first", "one", 1, "validation", "main", "all", 123, 2, 2, "msa.fasta", "truth.tsv"))
                output.writerow(("second", "one", 2, "test", "main", "all", 124, 2, 2, "msa.fasta", "truth.tsv"))
            with self.assertRaisesRegex(ValueError, "overlapping"):
                load_inputs(manifest, dict(validation_seed_groups=[], test_seed_groups=[]))

    def test_paired_family_bootstrap_and_factorial_interaction(self):
        rows = []
        for family, replicate, scores in (("f1", 1, [0., .1, .2, .6]), ("f1", 2, [0., .1, .2, .4]),
                                          ("f1", 3, [0., .1, .2, np.nan]), ("f2", 1, [0., .1, .2, .2]),
                                          ("f3", 1, [0., .1, np.nan, .4])):
            rows.extend(dict(family_id=family, replicate_id=replicate, method=name, auprc=value)
                        for name, value in zip(FACTORIAL, scores))
        details, summary = paired_rows(rows, ("auprc",), {"interaction": (("D", 1), ("B", -1), ("C", -1), ("A", 1))})
        self.assertAlmostEqual(details[0]["delta"], .2)
        self.assertEqual(details[0]["excluded_replicates"], "3")
        self.assertAlmostEqual(details[1]["delta"], -.1)
        stat = summary[0]
        self.assertEqual((stat["n_valid"], stat["invalid_families"], stat["partial_families"]), (2, "f3", "f1"))
        self.assertAlmostEqual(stat["mean_delta"], .05)
        self.assertAlmostEqual(stat["median_delta"], .05)
        self.assertEqual((stat["wins"], stat["ties"], stat["losses"]), (1, 0, 1))
        np.testing.assert_allclose([stat["ci_low"], stat["ci_high"]], [-.1, .2])
        self.assertEqual(bootstrap_interval([.2, -.1], seed=10), bootstrap_interval([.2, -.1], seed=10))
