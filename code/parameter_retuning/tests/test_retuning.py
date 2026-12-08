from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from parameter_retuning.run import DATASET, load_splits, select_rvne_by_auc
from baseline.scoring_methods.rvne import DEFAULT_PARAMETERS, RVNEParameters


class RetuningTests(unittest.TestCase):
    def test_packaged_validation_and_test_are_disjoint(self):
        validation, held_out = load_splits(DATASET)
        self.assertEqual((len(validation), len(held_out)), (24, 32))
        self.assertEqual({family.seed // 100 for family in validation}, {201, 202, 203})
        self.assertEqual({family.seed // 100 for family in held_out}, {401, 402, 403, 404})
        for families, expected in ((validation, 18), (held_out, 24)):
            mixed = [family for family in families
                     if np.unique(family.truth.conserved[family.sites.valid]).size == 2]
            self.assertEqual(len(mixed), expected)

    def test_tuning_uses_final_auc_and_excludes_single_class_msas(self):
        sites = SimpleNamespace(valid=np.array([True, False, True]), coverage=np.array([1., 0., 1.]))
        uniform = SimpleNamespace(sites=sites, truth=SimpleNamespace(conserved=np.ones(3, dtype=bool)))
        mixed = SimpleNamespace(sites=sites, truth=SimpleNamespace(conserved=np.array([True, False, False])))
        grid = (RVNEParameters(0., 0., 0.), RVNEParameters(.7, .7, .7), DEFAULT_PARAMETERS)
        scores = np.array([[2., 1.], [1., 2.], [1., 2.]])
        with (patch("parameter_retuning.run.paper_parameter_grid", return_value=grid),
              patch("parameter_retuning.run.score_grid", return_value=scores) as scorer,
              patch("parameter_retuning.run.scaw.contextual_scores",
                    side_effect=lambda raw, *_: SimpleNamespace(scores=raw[::-1]))):
            selected, rows = select_rvne_by_auc([uniform, mixed])
            scorer.assert_called_once_with(sites, grid)
        self.assertEqual(selected, DEFAULT_PARAMETERS)
        self.assertEqual([(row["mean_auroc"], row["n"]) for row in rows], [(1., 1), (1., 1), (0., 1)])
