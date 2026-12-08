"""Score an aligned protein FASTA with SCAW-RVNE."""

from pathlib import Path

from baseline.cli import score_rvne


if __name__ == "__main__":
    example = Path(__file__).resolve().parent / "data" / "example" / "small_alignment.fasta"
    raise SystemExit(score_rvne(prog="python run_scaw_rvne.py",
                               default_input=example, default_method="scaw-rvne"))
