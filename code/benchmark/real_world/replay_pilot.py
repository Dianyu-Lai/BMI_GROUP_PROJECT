"""Recheck and score the manually cross-verified PF01177 seed pilot."""

import argparse
import json
from pathlib import Path

import numpy as np

from benchmark.run_expansion import DEFAULT_SETTINGS, load_column_parameters, load_settings
from . import acquire
from .build_dataset import read_table, select_sequences, write_table
from .evaluate import GAPS, METRICS, OUTPUT, rank_metrics, score_methods
from .mapping import reference_row, stockholm
from .validate_dataset import require


RESULTS = OUTPUT / "pilot_pf01177"


def replay(root, output, settings):
    source = root / "PF01177_sources.json"
    if not source.is_file():
        source = root / "sources.json"
    provenance = json.loads(source.read_text(encoding="utf-8"))
    for name, record in provenance["files"].items():
        require(acquire.digest(root / name) == record["sha256"], f"pilot source checksum mismatch: {name}")
    stock = stockholm(acquire.text_body((root / "PF01177.seed.sto.gz").read_bytes()), "PF01177")
    cif = acquire.text_body((root / "1b73.cif.gz").read_bytes())
    require(cif.lower().startswith("data_1b73"), "pilot structure identity mismatch")
    sequence = (root / "P56868.fasta").read_text(encoding="ascii").splitlines()[1]
    domain_start, domain_end = 3, 204
    name, _, _, pos_to_col = reference_row(stock, "P56868", "MURI_AQUPY", sequence, domain_start, domain_end)
    alignment, unique_n = select_sequences(stock.alignment, name, 500)
    coordinates = "PF01177_coordinates.tsv" if "PF01177_coordinates.tsv" in provenance["files"] else "verified_coordinates.tsv"
    positions = read_table(root / coordinates)
    expected = set()
    for row in positions:
        pos, col = int(row["uniprot_position"]), int(row["pfam_seed_column"])
        require(pos_to_col.get(pos) == col and sequence[pos - 1] == row["amino_acid"] and
                alignment.sequences[0][col - 1] == row["amino_acid"], f"pilot column mismatch: {pos}")
        expected.add(col)
    require(len(expected) == len(positions) == 6, "pilot positions missing or duplicated")
    parameters, context, _ = load_settings(settings)
    column = load_column_parameters(settings)
    labels = np.isin(np.arange(1, alignment.length + 1), sorted(expected))
    reference = np.isin(np.arange(1, alignment.length + 1),
                        [col for pos, col in pos_to_col.items() if domain_start <= pos <= domain_end])
    results = []
    for gap in GAPS:
        valid, methods = score_methods(alignment, gap, parameters, context, column_parameters=column)
        common = valid & reference & np.logical_and.reduce([np.isfinite(values) for values in methods.values()])
        for method, scores in methods.items():
            metrics, _ = rank_metrics(np.round(scores[common], 12), labels[common])
            require(bool(metrics), "pilot lacks eligible positive and background columns")
            results.append(dict(pfam="PF01177", uniprot="P56868", alignment="seed", gap_threshold=gap,
                                method=method, positive_columns=int(labels[common].sum()),
                                background_columns=int((~labels[common]).sum()),
                                positive_prevalence=float(labels[common].mean()), **metrics))
    write_table(output / "pilot_metrics_by_method.tsv", results, ("pfam", "uniprot", "method", "gap_threshold", *METRICS))
    acquire.write_json(output / "pilot_validation.json", dict(
        validation="manual_source_cross_check_and_offline_column_replay", independent_families=1,
        source_sequence_count=stock.alignment.size, selected_sequence_count=alignment.size,
        unique_sequence_count=unique_n, alignment_length=alignment.length,
        mean_gap_fraction=sum(seq.count("-") for seq in alignment.sequences) / (alignment.size * alignment.length),
        reference_row=name, pfam_accession=stock.metadata["AC"], clan=stock.metadata["CL"],
        domain_start=domain_start, domain_end=domain_end, mapped_positive_columns=sorted(expected),
        settings_sha256=acquire.digest(settings), confidence_interval_status="one_independent_family"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=acquire.DATA)
    parser.add_argument("--output", type=Path, default=RESULTS)
    parser.add_argument("--parameters", type=Path, default=DEFAULT_SETTINGS)
    args = parser.parse_args()
    replay(args.data, args.output, args.parameters)


if __name__ == "__main__":
    main()
