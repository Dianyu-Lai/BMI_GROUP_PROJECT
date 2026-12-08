"""Run the submission's scoring smoke and regression checks."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from baseline.cli import score_rvne


class ScoringTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        self.example = Path(__file__).resolve().parent / "data" / "example" / "small_alignment.fasta"

    def score(self, name, *options):
        output = self.directory / f"{name}.tsv"
        self.assertEqual(score_rvne(["--output", str(output), *options],
                                    default_input=self.example, default_method="scaw-rvne"), 0)
        return output

    def test_bundled_example(self):
        with self.score("example").open(encoding="utf-8", newline="") as handle:
            sites = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(sites), 20)
        self.assertEqual(sum(bool(site["score"]) for site in sites), 19)

    def test_max_gap_settings_round_trip_and_override(self):
        settings = str(self.directory / "settings.json")
        original = self.score("original", "--max-gap", "0.4", "--settings-output", settings)
        replay = self.score("replay", "--settings", settings)
        override = self.score("override", "--settings", settings, "--max-gap", "0")
        self.assertEqual(replay.read_bytes(), original.read_bytes())
        self.assertEqual(override.read_bytes(), self.score("strict", "--max-gap", "0").read_bytes())
        self.assertNotEqual(override.read_bytes(), original.read_bytes())


def main() -> int:
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(ScoringTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
