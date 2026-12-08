"""Run all bundled unit and integration tests."""

from pathlib import Path
import unittest


TEST_MODULES = (
    "baseline", "scaw_rvne", "benchmark", "benchmark/real_world", "parameter_retuning",
    "data_generation", "msa_alignment", "frontend",
)


def main() -> int:
    root = Path(__file__).resolve().parent
    suites = [unittest.TestLoader().discover(str(root / module / "tests"))
              for module in TEST_MODULES]
    result = unittest.TextTestRunner(verbosity=2).run(unittest.TestSuite(suites))
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
