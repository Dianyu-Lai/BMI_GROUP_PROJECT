"""Run the INDELible generator directly from a repository checkout."""

from pathlib import Path
import sys


CODE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(CODE))

try:
    from data_generation.cli import main
except ModuleNotFoundError as error:
    if error.name != "numpy":
        raise
    raise SystemExit('Install NumPy with `python -m pip install "numpy>=1.26,<3"`.') from None


if __name__ == "__main__":
    raise SystemExit(main())
