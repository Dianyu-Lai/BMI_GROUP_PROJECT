"""Build or validate the M-CSA/Pfam dataset and its source snapshots."""

import argparse
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from hashlib import sha256
from functools import lru_cache
import json
from pathlib import Path
import platform
import re
import sys

import numpy as np

from baseline.column_wise_scoring import Alignment, GAPS, read_fasta
from baseline.existing_methods import site_profiles
from ..storage import fingerprint, read_tsv, write_tsv
from . import acquire
from .acquire import MissingSource
from .mapping import (MappingFailure, domains, pdb_to_uniprot, reference_row, residue_columns,
                      stockholm, structure_index)


VERSION = "real_world_v1"
POLICY = Path(__file__).with_name("evidence.json")
SELECTION_SEED = 2071
PRIMARY_GAP = .3
PILOT_IDS = (1, 3, 4, 5, 8)
FAMILY_FIELDS = ("instance_id", "pfam", "uniprot", "domain_start", "domain_end", "reference_row", "msa")
RESIDUE_FIELDS = ("residue_id", "mcsa_id", "instance_id", "uniprot", "uniprot_position", "pfam",
                  "column", "mapping_status", "role_types")
AUDIT_FIELDS = ("mcsa_id", "uniprot", "pfam", "mapping_status", "detail")


@dataclass(frozen=True)
class Selection:
    sequence_cap: int = 500
    minimum_sequences: int = 5
    gap_threshold: float = PRIMARY_GAP


def sequence_selection_key(name):
    return sha256(f"{SELECTION_SEED}:{name}".encode()).digest(), name


def select_sequences(alignment, reference, cap):
    rows = dict(zip(alignment.ids, alignment.sequences))
    keep = {rows[reference]: reference}
    for name, sequence in sorted(rows.items()):
        if any(aa not in GAPS for aa in sequence):
            keep.setdefault(sequence, name)
    other = set(keep.values()) - {reference}
    ranked = sorted(other, key=sequence_selection_key)
    ids = (reference, *sorted(ranked[:cap - 1]))
    return Alignment(ids, tuple(rows[name] for name in ids)), len(keep)


def load_clans(path):
    if path is None:
        return {}
    return {columns[0]: columns[1] for line in acquire.text_body(path.read_bytes()).splitlines()
            if len(columns := line.split("\t")) >= 2 and re.fullmatch(r"PF\d{5}", columns[0])}


def residue_record(entry, residue, chain, accession, policy, index):
    references = acquire.evidence_references(entry, residue, policy)
    direct = [row for row in residue["residue_sequences"] if row.get("is_reference") is True
              and row.get("uniprot_id") == accession]
    roles = sorted({role["function_type"] for role in residue["roles"] if role.get("function_type")})
    return dict(mcsa_id=entry["mcsa_id"], residue_id=f"{entry['mcsa_id']}:{index}",
                pdb=chain.get("pdb_id", ""), author_chain=chain.get("chain_name", ""),
                author_residue=chain.get("auth_resid", ""), assembly_residue=chain.get("resid", ""),
                assembly_chain=chain.get("assembly_chain_name", ""), assembly=chain.get("assembly", ""),
                source_amino_acid=chain.get("code", ""), uniprot=accession,
                original_uniprot_coordinates=acquire.json_text(direct),
                roles=acquire.json_text(residue["roles"]), role_types=",".join(roles),
                role_summary=residue.get("roles_summary", ""), function=residue.get("main_annotation", ""),
                function_location=residue.get("function_location_abv", ""), ptm=residue.get("ptm", ""),
                evidence=acquire.json_text(references), qualifying_evidence=acquire.experimental(references),
                evidence_classes=",".join(sorted({c for ref in references for c in ref["classes"]})),
                source_annotation=acquire.json_text(residue)), direct


def build(root, cache, ids, policy, selection, clans):
    labels, audit, excluded, instances, entries, swiss_rows = [], [], [], [], [], []
    proteins = {}
    grouped = defaultdict(list)
    counters = Counter()

    @lru_cache(maxsize=10)
    def alignment_source(family, kind):
        return stockholm(acquire.pfam_stockholm(cache, family, kind), family)

    @lru_cache(maxsize=24)
    def structure(pdb):
        listing, xml = acquire.structure_records(cache, pdb)
        return structure_index(acquire.json_text(listing), xml)

    for entry, residue_rows in acquire.mcsa_records(cache, ids):
        accession = entry.get("reference_uniprot_id") or ""
        entry_id = entry["mcsa_id"]
        entry_rows = []
        for index, residue in enumerate(sorted(residue_rows, key=acquire.json_text), start=1):
            chains = [row for row in residue["residue_chains"] if row.get("is_reference") is True]
            chains = chains or [{}]
            for chain in chains:
                row, direct = residue_record(entry, residue, chain, accession, policy, index)
                entry_rows.append((row, direct, chain))
        entry_evidence = acquire.evidence_references(entry, {}, policy)
        supported = acquire.experimental(entry_evidence) or any(row["qualifying_evidence"] for row, _, _ in entry_rows)
        sequence_ids = [item.get("uniprot_id", "") for item in (entry.get("protein") or {}).get("sequences", [])]
        entries.append(dict(mcsa_id=entry_id, enzyme_name=entry["enzyme_name"], description=entry.get("description", ""),
                            uniprot=accession, uniprot_ids=",".join(sorted(set(sequence_ids))),
                            pdb_ids=",".join(sorted({row["pdb"] for row, _, _ in entry_rows if row["pdb"]})),
                            ec=";".join(entry.get("all_ecs") or []), experimental_support=supported,
                            evidence=acquire.json_text(entry_evidence), reaction=acquire.json_text(entry.get("reaction")),
                            protein=acquire.json_text(entry.get("protein"))))
        counters["entries_retrieved"] += 1
        counters["experimentally_supported_entries"] += supported
        counters["curated_residue_annotations"] += len(residue_rows)
        reason = None
        if not supported:
            reason = "unmapped_evidence_not_experimental"
        elif not accession or not entry.get("is_reference_uniprot_id"):
            reason = "unmapped_missing_reference_uniprot"
        elif not re.fullmatch(r"[A-Z0-9]{6,10}(?:-\d+)?", accession):
            reason = "unmapped_invalid_reference_uniprot"
        elif not residue_rows:
            reason = "unmapped_missing_curated_residues"
        else:
            try:
                if accession not in proteins:
                    proteins[accession] = acquire.uniprot_record(cache, accession)
            except MissingSource:
                reason = "unmapped_missing_reference_uniprot"
        if reason:
            excluded.append(dict(mcsa_id=entry_id, uniprot=accession, mapping_status=reason))
        for row, direct, chain in entry_rows:
            try:
                if reason or not row["qualifying_evidence"]:
                    raise MappingFailure(reason or "unmapped_evidence_not_experimental")
                pdb = row["pdb"].lower()
                if not re.fullmatch(r"[0-9][a-z0-9]{3}", pdb):
                    raise MappingFailure("unmapped_missing_structure")
                if row["ptm"]:
                    raise MappingFailure("unmapped_modified_or_noncanonical", str(row["ptm"]))
                sequence = proteins[accession]["sequence"]["value"]
                row.update(pdb_to_uniprot(chain, accession, sequence, direct, structure(pdb)))
            except MissingSource as error:
                audit.append(dict(row, mapping_status="unmapped_missing_structure", detail=str(error)))
            except MappingFailure as error:
                audit.append(dict(row, mapping_status=error.status, detail=str(error)))
            else:
                grouped[accession].append(row)

    alignments, column_rows = {}, []
    candidate_families, candidate_proteins = set(), set()
    for accession, protein in sorted(proteins.items()):
        sequence = protein["sequence"]["value"]
        features = list(acquire.swissprot_features(protein))
        rows = grouped[accession]
        candidates = list(domains(acquire.pfam_hits(cache, accession), accession))
        if not candidates:
            excluded.append(dict(uniprot=accession, mapping_status="unmapped_missing_pfam"))
        else:
            candidate_proteins.add(accession)
        covered = set()
        for family, start, end, meta in candidates:
            candidate_families.add(family)
            candidate = dict(uniprot=accession, pfam=family, domain_start=start, domain_end=end)
            if start is None or not end <= len(sequence) or meta.get("type") not in {"domain", "family", "repeat"}:
                excluded.append(dict(candidate, mapping_status="excluded_unsuitable_domain"))
                continue
            local = [row for row in rows if start <= row["uniprot_position"] <= end]
            if not local:
                excluded.append(dict(candidate, mapping_status="excluded_no_structurally_mapped_site_in_domain"))
                continue
            iid = f"{accession}_{family}_{start}-{end}"
            covered.update(row["residue_id"] for row in local)
            selected, failures = None, []
            for kind in ("full", "seed"):
                try:
                    stock = alignment_source(family, kind)
                    row_id, row_start, row_end, columns = reference_row(
                        stock, accession, protein.get("uniProtkbId"), sequence, start, end)
                    alignment, unique_n = select_sequences(stock.alignment, row_id, selection.sequence_cap)
                    if alignment.size < selection.minimum_sequences:
                        raise MappingFailure("excluded_too_few_sequences")
                    sites = site_profiles(alignment, selection.gap_threshold)
                    positives = {columns[row["uniprot_position"]] for row in local
                                 if row["uniprot_position"] in columns}
                    reference_domain_columns = {column for pos, column in columns.items() if start <= pos <= end}
                    eligible = {column for column in reference_domain_columns if sites.valid[column - 1]}
                    if not (positives & eligible) or not (eligible - positives):
                        raise MappingFailure("excluded_no_positive_or_background_after_gap_filter")
                    selected = stock, row_id, row_start, row_end, columns, alignment, unique_n, sites, positives
                except MissingSource as error:
                    failures.append(f"{kind}: unavailable ({error})")
                except MappingFailure as error:
                    failures.append(f"{kind}: {error.status} {error}".strip())
                else:
                    break
            if selected is None:
                excluded.append(dict(candidate, instance_id=iid, mapping_status="excluded_no_usable_alignment",
                                     detail="; ".join(failures)))
                audit.extend(dict(row, **{k: v for k, v in candidate.items() if k != "uniprot"},
                                  instance_id=iid, mapping_status="unmapped_no_usable_alignment",
                                  detail="; ".join(failures)) for row in local)
                continue
            stock, row_id, row_start, row_end, columns, alignment, unique_n, sites, positives = selected
            accepted = []
            for row in local:
                column = columns.get(row["uniprot_position"])
                mapped = dict(row, instance_id=iid, pfam=family, column=column,
                              mapping_status=row["structure_status"] if column else "unmapped_outside_alignment_row")
                audit.append(mapped)
                if column:
                    accepted.append(mapped)
            labels.extend(accepted)
            msa = f"processed/msas/{iid}.fasta"
            alignments[msa] = alignment
            counts = Counter(row["uniprot_position"] for row in accepted)
            instances.append(dict(candidate, instance_id=iid, mcsa_id=",".join(sorted({str(r["mcsa_id"]) for r in local})),
                                  pdb=",".join(sorted({r["pdb"] for r in accepted})),
                                  reference_chain=",".join(sorted({r["author_chain"] for r in accepted})),
                                  family_name=meta.get("name", ""), family_description=stock.metadata.get("DE", ""),
                                  family_accession_version=stock.metadata["AC"],
                                  clan=clans.get(family) or stock.metadata.get("CL", ""),
                                  alignment_type=kind, source_sequence_count=stock.alignment.size,
                                  unique_sequence_count=unique_n, sequence_count=alignment.size,
                                  selection_seed=SELECTION_SEED, alignment_length=alignment.length,
                                  positive_residue_count=len(counts), positive_columns=len(positives),
                                  source_annotations=len({r["residue_id"] for r in accepted}),
                                  mean_gap_fraction=float(np.mean(1 - sites.coverage)),
                                  reference_domain_coverage=len(reference_domain_columns) / (end - start + 1),
                                  mapping_success_rate=len({r["residue_id"] for r in accepted}) /
                                  len({r["residue_id"] for r in local}),
                                  evidence_classes=",".join(sorted({c for r in accepted
                                                                    for c in r["evidence_classes"].split(",")})),
                                  reference_organism=protein.get("organism", {}).get("scientificName", ""),
                                  reference_taxon=protein.get("organism", {}).get("taxonId", ""),
                                  reference_row=row_id, row_start=row_start, row_end=row_end, msa=msa,
                                  fallback_reasons="; ".join(failures)))
            reverse = {column: pos for pos, column in columns.items()}
            for column in range(1, alignment.length + 1):
                position = reverse.get(column)
                column_rows.append(dict(instance_id=iid, column=column, uniprot_position=position,
                                        annotation="positive" if column in positives else "unlabeled",
                                        gap_fraction=float(1 - sites.coverage[column - 1]),
                                        primary_eligible=int(column in eligible)))
            for feature in features:
                if feature["start"] <= end and feature["end"] >= start:
                    position = feature["start"]
                    exact = position == feature["end"] and start <= position <= end
                    swiss_rows.append(dict(feature, instance_id=iid, pfam=family,
                                           column=columns.get(position) if exact else None,
                                           overlaps_mcsa=int(exact and position in counts)))
        audit.extend(dict(row, mapping_status="unmapped_outside_pfam_domain") for row in rows
                     if row["residue_id"] not in covered)

    counters.update(reference_proteins=len(proteins), reviewed_reference_proteins=sum(
        row["entryType"].startswith("UniProtKB reviewed") for row in proteins.values()),
        reference_proteins_with_pfam=len(candidate_proteins), candidate_pfam_families=len(candidate_families),
        instances=len(instances), distinct_pfam_families=len({row["pfam"] for row in instances}),
        mapped_source_annotations=len({row["residue_id"] for row in labels}),
        mapped_accession_positions=len({(row["uniprot"], row["uniprot_position"]) for row in labels}))
    counters["annotation_mapping_fraction"] = (counters["mapped_source_annotations"] /
                                               counters["curated_residue_annotations"]
                                               if counters["curated_residue_annotations"] else 0)
    counters["structure_mapped_source_annotations"] = len({r["residue_id"] for rows in grouped.values() for r in rows})
    for relative, alignment in alignments.items():
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in zip(alignment.ids, alignment.sequences)),
                        encoding="ascii", newline="\n")
    tables = {
        "manifests/family_manifest.tsv": (instances, FAMILY_FIELDS),
        "manifests/residue_labels.tsv": (labels, RESIDUE_FIELDS),
        "manifests/mapping_audit.tsv": (audit, (*AUDIT_FIELDS, "residue_id")),
        "manifests/excluded_candidates.tsv": (excluded, AUDIT_FIELDS),
        "manifests/mcsa_entries.tsv": (entries, ("mcsa_id", "uniprot", "experimental_support")),
        "processed/annotations/column_labels.tsv": (column_rows, ("instance_id", "column", "annotation")),
        "processed/annotations/swissprot_features.tsv": (swiss_rows, ("instance_id", "feature_type", "column")),
    }
    for relative, (rows, fields) in tables.items():
        write_tsv(root / relative, rows, fields)
    manifest = dict(dataset_version=VERSION, mcsa_filter=list(ids), cohort="pilot" if ids else "catalogue",
                    selection=asdict(selection), sampling="exact deduplication; deterministic SHA-256 order above cap; reference retained",
                    sampling_seed=SELECTION_SEED, evidence_policy=policy, sources=cache.used,
                    statistics=dict(counters), mapping_status_counts=dict(Counter(row["mapping_status"] for row in audit)),
                    exclusion_counts=dict(Counter(row["mapping_status"] for row in excluded)),
                    swissprot_mapped_features=sum(bool(row["column"]) for row in swiss_rows),
                    swissprot_overlap_features=sum(row["overlaps_mcsa"] for row in swiss_rows),
                    python=platform.python_version(), numpy=np.__version__,
                    files={relative: fingerprint(root / relative) for relative in sorted((*tables, *alignments))})
    acquire.write_json(root / "manifests/dataset_manifest.json", manifest)
    return counters


def require(test, message):
    if not test:
        raise ValueError(message)


def validate(root):
    manifest = json.loads((root / "manifests/dataset_manifest.json").read_text(encoding="utf-8"))
    for relative, checksum in manifest["files"].items():
        require(fingerprint(root / relative) == checksum, f"file checksum mismatch: {relative}")
    cache = acquire.Snapshot(root / "raw", offline=True)
    for relative, record in manifest["sources"].items():
        try:
            cache.get(relative, record["url"])
        except acquire.MissingSource:
            require(record["status"] != "ok", f"missing successfully acquired input: {relative}")
        require(cache.used[relative] == record, f"source provenance mismatch: {relative}")
    families = read_tsv(root / "manifests/family_manifest.tsv")
    labels, columns = defaultdict(list), defaultdict(list)
    for row in read_tsv(root / "manifests/residue_labels.tsv"):
        labels[row["instance_id"]].append(row)
    for row in read_tsv(root / "processed/annotations/column_labels.tsv"):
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
                dataset_manifest_sha256=fingerprint(root / "manifests/dataset_manifest.json"))


def validate_cli(argv):
    parser = argparse.ArgumentParser(description="Validate the saved dataset against its source snapshots.")
    parser.add_argument("--data", type=Path, default=acquire.DATA)
    args = parser.parse_args(argv)
    try:
        print(acquire.json_text(validate(args.data)))
    except (OSError, ValueError, KeyError) as error:
        print(f"Dataset validation failed: {error}", file=sys.stderr)
        return 1
    return 0


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "validate":
        return validate_cli(argv[1:])
    parser = argparse.ArgumentParser(description=__doc__, epilog="Use 'validate --help' for validate options.")
    parser.add_argument("--data", type=Path, default=acquire.DATA)
    parser.add_argument("--entries", type=int, nargs="+", help="explicit M-CSA IDs for a bounded cohort")
    parser.add_argument("--pilot", action="store_true", help="use the predefined small feasibility cohort")
    parser.add_argument("--offline", action="store_true", help="use only verified local snapshots")
    parser.add_argument("--evidence", type=Path, default=POLICY)
    parser.add_argument("--clans", type=Path, help="optional official Pfam-A.clans.tsv.gz for the chosen release")
    parser.add_argument("--sequence-cap", type=int, default=Selection.sequence_cap)
    parser.add_argument("--max-gap", type=float, default=Selection.gap_threshold)
    args = parser.parse_args(argv)
    if (args.entries and args.pilot or args.sequence_cap < Selection.minimum_sequences or
            (args.entries and min(args.entries) < 1) or not 0 <= args.max_gap <= 1):
        parser.error("use positive entry IDs, one entry selection option, a cap of at least five and a gap cutoff in [0, 1]")
    ids = tuple(sorted(set(args.entries or (PILOT_IDS if args.pilot else ()))))
    cache = acquire.Snapshot(args.data / "raw", args.offline)
    policy = json.loads(args.evidence.read_text(encoding="utf-8"))
    try:
        counters = build(args.data, cache, ids, policy, Selection(args.sequence_cap, gap_threshold=args.max_gap),
                         load_clans(args.clans))
    except (OSError, ValueError, KeyError, TypeError) as error:
        print(f"Dataset build failed: {error}", file=sys.stderr)
        return 1
    print(acquire.json_text(counters))
    if not counters["instances"]:
        print("Dataset has zero eligible instances. See the mapping and exclusion tables.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
