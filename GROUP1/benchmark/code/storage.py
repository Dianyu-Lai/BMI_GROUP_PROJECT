"""Shared result paths, checksums, and TSV formats for the benchmark workflows."""

import csv
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile


BENCHMARK = Path(__file__).resolve().parents[1]
PROJECT = BENCHMARK.parent
RAW_RESULTS = BENCHMARK / "result" / "raw_results.zip"
RUNS = BENCHMARK / "runs"
STUDY = "scaw_revision"
STUDY_PARAMETERS = f"{STUDY}/parameters.json"


def read_result(member):
    with ZipFile(RAW_RESULTS) as archive:
        return archive.read(member)


def load_study_settings():
    return json.loads(read_result(STUDY_PARAMETERS))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    """Keep fixed schema columns first, including fields absent from every row."""
    columns = dict.fromkeys(fields or ())
    columns.update(dict.fromkeys(key for row in rows for key in row))
    path.parent.mkdir(parents=True, exist_ok=True)
    line_ending = "\r\n" if fields is None else "\n"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, tuple(columns), delimiter="\t", lineterminator=line_ending)
        writer.writeheader()
        writer.writerows(rows)


def fingerprint(path):
    digest = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()
