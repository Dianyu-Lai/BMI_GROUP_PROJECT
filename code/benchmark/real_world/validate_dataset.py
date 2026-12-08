"""Check source checksums, reference coordinates and positive-unlabeled labels."""

import argparse
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np

from baseline.msa import read_fasta
from baseline.scoring_methods.rvne import site_profiles
from . import acquire
from .build_dataset import read_table
from .mapping import pdb_to_uniprot, residue_columns, structure_index


def require(test, message):
    if not test:
        raise ValueError(message)


def validate(root):
    manifest = json.loads((root / "manifests/dataset_manifest.json").read_text(encoding="utf-8"))
    for relative, checksum in manifest["files"].items():
        require(acquire.digest(root / relative) == checksum, f"file checksum mismatch: {relative}")
    cache = acquire.Snapshot(root / "raw", offline=True)
    for relative, record in manifest["sources"].items():
        try:
            cache.get(relative, record["url"])
        except acquire.MissingSource:
            require(record["status"] != "ok", f"missing successfully acquired input: {relative}")
        require(cache.used[relative] == record, f"source provenance mismatch: {relative}")
    families = read_table(root / "manifests/family_manifest.tsv")
    labels, columns = defaultdict(list), defaultdict(list)
    for row in read_table(root / "manifests/residue_labels.tsv"):
        labels[row["instance_id"]].append(row)
    for row in read_table(root / "processed/annotations/column_labels.tsv"):
        columns[row["instance_id"]].append(row)
    ids = {family["instance_id"] for family in families}
    require(bool(ids), "no eligible real-world benchmark instances")
    require(len(ids) == len(families) and ids == labels.keys() == columns.keys(),
            "inconsistent or duplicate instance IDs")

    @lru_cache(maxsize=24)
    def structure(pdb):
        listing, xml = acquire.structure_records(cache, pdb)
        return structure_index(acquire.json_text(listing), xml)

    total_positive_columns = 0
    for family in families:
        iid = family["instance_id"]
        with (root / family["msa"]).open(encoding="ascii") as handle:
            alignment = read_fasta(handle)
        require(all(name.isascii() and name.isprintable() and not any(c.isspace() for c in name)
                    for name in alignment.ids), f"invalid alignment ID: {iid}")
        require(alignment.size == int(family["sequence_count"]) and
                alignment.length == int(family["alignment_length"]), f"invalid family dimensions: {iid}")
        require(len(set(alignment.sequences)) == alignment.size, f"duplicate selected sequences: {iid}")
        reference = alignment.sequences[alignment.ids.index(family["reference_row"])]
        protein = acquire.uniprot_record(cache, family["uniprot"])
        start, end, row_start, row_end = map(int, (family["domain_start"], family["domain_end"],
                                                  family["row_start"], family["row_end"]))
        positions = residue_columns(reference, row_start, row_end, protein["sequence"]["value"])
        allowed = {col for pos, col in positions.items() if start <= pos <= end}
        positive, seen = set(), set()
        for row in labels[iid]:
            column, position = int(row["column"]), int(row["uniprot_position"])
            key = (row["residue_id"], row["pdb"], row["author_chain"], row["author_residue"], row["assembly"],
                   row["assembly_chain"])
            require(key not in seen, f"duplicate source residue/chain: {iid} {key}")
            seen.add(key)
            require(row["mapping_status"] in {"mapped_exact", "mapped_sifts"} and
                    row["uniprot"] == family["uniprot"] and row["pfam"] == family["pfam"] and
                    acquire.experimental(json.loads(row["evidence"])) and
                    column in allowed and positions.get(position) == column and
                    reference[column - 1] == row["amino_acid"], f"invalid positive coordinate: {iid} {key}")
            src = json.loads(row["source_annotation"])
            candidates = [chain for chain in src["residue_chains"] if chain.get("is_reference") is True
                          and chain.get("pdb_id") == row["pdb"] and chain.get("chain_name") == row["author_chain"]
                          and str(chain.get("auth_resid")) == row["author_residue"]
                          and chain.get("assembly_chain_name") == row["assembly_chain"]
                          and str(chain.get("assembly")) == row["assembly"]]
            require(len(candidates) == 1, f"reference-chain source mismatch: {iid} {key}")
            mapped = pdb_to_uniprot(candidates[0], family["uniprot"], protein["sequence"]["value"],
                                    json.loads(row["original_uniprot_coordinates"]), structure(row["pdb"].lower()))
            require(mapped["uniprot_position"] == position and mapped["structure_status"] == row["mapping_status"]
                    and str(mapped["label_seq_id"]) == row["label_seq_id"]
                    and mapped["label_asym_id"] == row["label_asym_id"],
                    f"SIFTS evidence mismatch: {iid} {key}")
            positive.add(column)
        require(len(positive) == int(family["positive_columns"]), f"positive count mismatch: {iid}")
        threshold = manifest["selection"]["gap_threshold"]
        sites = site_profiles(alignment, threshold)
        eligible = {column for column in allowed if sites.valid[column - 1]}
        require(bool(positive & eligible) and bool(eligible - positive), f"missing positive or background: {iid}")
        table = columns[iid]
        require([int(row["column"]) for row in table] == list(range(1, alignment.length + 1)),
                f"incomplete or duplicate column labels: {iid}")
        reverse = {column: position for position, column in positions.items()}
        for index, row in enumerate(table, start=1):
            require((row["annotation"] == ("positive" if index in positive else "unlabeled")) and
                    int(row["primary_eligible"]) == int(index in eligible) and
                    (int(row["uniprot_position"]) if row["uniprot_position"] else None) == reverse.get(index) and
                    np.isclose(float(row["gap_fraction"]), 1 - sites.coverage[index - 1]),
                    f"column label or eligibility mismatch: {iid} column {index}")
        total_positive_columns += len(positive)
    return dict(status="passed", instances=len(ids), families=len({row["pfam"] for row in families}),
                positive_columns=total_positive_columns, verified_sources=len(cache.used),
                dataset_manifest_sha256=acquire.digest(root / "manifests/dataset_manifest.json"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=acquire.DATA)
    args = parser.parse_args()
    try:
        print(acquire.json_text(validate(args.data)))
    except (OSError, ValueError, KeyError) as error:
        print(f"Dataset validation failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
