"""Score a bounded cohort verified against public PDBe/SIFTS graph records."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
import gzip
from hashlib import sha256
from heapq import nsmallest
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from baseline.msa import Alignment, GAPS as AMINO_GAPS, read_fasta
from benchmark.paired_statistics import BOOTSTRAP_SAMPLES, BOOTSTRAP_SEED, paired_rows
from benchmark.run_expansion import DEFAULT_SETTINGS, load_column_parameters, load_settings
from . import acquire
from .build_dataset import SELECTION_SEED, Selection, select_sequences, sequence_selection_key, write_table
from .evaluate import GAPS, METRICS, OUTPUT, rank_metrics, score_methods
from .mapping import ROW_ID, Stockholm, author_number, pdb_to_uniprot, reference_row, residue_columns, stockholm
from .validate_dataset import require


RESULTS = OUTPUT / "verified_followup"


def protein_block_interval(values_by_protein):
    """Resample reference proteins while retaining all of their family instances."""
    groups = list(values_by_protein.values())
    if len(groups) < 2:
        return None, None
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = rng.integers(len(groups), size=(BOOTSTRAP_SAMPLES, len(groups)))
    totals = np.array([sum(values) for values in groups])
    counts = np.array([len(values) for values in groups])
    means = totals[draws].sum(axis=1) / counts[draws].sum(axis=1)
    return np.quantile(means, (.025, .975)).tolist()


def map_observations(protein, accession):
    structures, links = defaultdict(list), defaultdict(list)
    for author, label, number, insertion, label_pos, residue, observed in protein["pdbe"]:
        if observed > 0:
            structures[author, author_number(f"{number}{insertion}")].append((label, label_pos, residue))
    for page in protein["sifts"]:
        for author, label, label_pos, number, insertion, observed, pos, uniprot_aa, pdb_aa in page["rows"]:
            coord = author_number(f"{number}{insertion}")
            require(any((label, label_pos) == row[:2] for row in structures[author, coord]),
                    f"PDBe/SIFTS label coordinate mismatch in {protein['pdb']}")
            flags = set() if observed == "Y" else {"not observed"}
            links[author, coord, accession].append((pos, pdb_aa, uniprot_aa, flags))
    mapped = {}
    for author, number, residue, assembly_chain, assembly, assembly_residue, pos, aa, roles, ptm in protein["mcsa"]:
        require(not ptm and pos not in mapped, f"unsupported or duplicate source annotation: {accession}:{pos}")
        mapping = pdb_to_uniprot(dict(chain_name=author, auth_resid=number, code=residue), accession,
                                protein["sequence"], [dict(resid=pos, code=aa)], (structures, links))
        mapped[pos] = dict(mapping, author_chain=author, author_residue=number, assembly_chain=assembly_chain,
                           assembly=assembly, assembly_residue=assembly_residue, roles=roles,
                           mcsa_id=protein["mcsa_id"], pdb=protein["pdb"], uniprot=accession,
                           qualifying_evidence_pmids=",".join(protein["evidence_pmids"]))
    return mapped


def full_stockholm_rows(handle, metadata, reference_aliases, accession):
    """Read a non-interleaved Stockholm file, yielding complete sequence rows."""
    require(next(handle, "").startswith("# STOCKHOLM 1."), "missing Stockholm header")
    for line in handle:
        if line.strip() == "//":
            require(not any(tail.strip() for tail in handle), "expected one Stockholm alignment")
            return
        if line.startswith("#=GF "):
            _, key, value = line.split(maxsplit=2)
            metadata.setdefault(key, value.rstrip())
        elif line.startswith("#=GS "):
            _, name, key, value = line.split(maxsplit=3)
            if key == "AC" and value.strip().split("/")[0].split(".")[0] == accession:
                reference_aliases[name] = accession
        elif not line.startswith("#") and line.strip():
            name, row = line.split()
            yield name, row.replace(".", "-").upper()
    raise ValueError("truncated Stockholm alignment")


def select_large_stockholm(source, family, accession, mnemonic, sequence, domain):
    metadata, aliases, digests, representatives = {}, {}, {}, {}
    width = None
    ref_ids = set()
    with gzip.open(source, "rt", encoding="utf-8") as handle:
        for name, row in full_stockholm_rows(handle, metadata, aliases, accession):
            if width is None:
                width = len(row)
            require(len(row) == width and name not in digests, f"expected complete unique rows in {family}")
            digest = sha256(row.encode("ascii")).digest()
            digests[name] = digest
            if row.strip("-") and (digest not in representatives or name < representatives[digest]):
                representatives[digest] = name
            parsed = ROW_ID.fullmatch(name)
            if parsed and {accession, mnemonic} & set(parsed[1].split("|")):
                ref_ids.add(name)
    require(metadata.get("AC", "").split(".")[0] == family and int(metadata["SQ"]) == len(digests),
            f"Stockholm family or sequence count mismatch for {family}")
    ref_ids.update(aliases.keys() & digests.keys())
    require(ref_ids, f"missing reference in {family}")

    # One duplicate group may be reserved for the reference after identifying its exact row.
    ranked = nsmallest(Selection.sequence_cap, representatives.values(), key=sequence_selection_key)
    wanted = ref_ids | set(ranked)
    with gzip.open(source, "rt", encoding="utf-8") as handle:
        rows = {name: row for name, row in full_stockholm_rows(handle, {}, {}, accession) if name in wanted}
    ref_stock = Stockholm(Alignment(tuple(sorted(ref_ids)), tuple(rows[name] for name in sorted(ref_ids))),
                          aliases, metadata)
    reference, start, end, _ = reference_row(ref_stock, accession, mnemonic, sequence, *domain)
    others = [name for name in ranked if digests[name] != digests[reference]][:Selection.sequence_cap - 1]
    ids = (reference, *sorted(others))
    return Alignment(ids, tuple(rows[name] for name in ids)), len(representatives), metadata, reference, start, end


def save_selections(root, full_directory, observations):
    records = {}
    for family, candidate in sorted(observations["families"].items()):
        source = full_directory / f"{family}.full.sto.gz"
        accession = candidate["uniprot"]
        protein = observations["proteins"][accession]
        if candidate.get("non_interleaved_full_alignment"):
            selected, unique, metadata, name, row_start, row_end = select_large_stockholm(
                source, family, accession, protein["mnemonic"], protein["sequence"], candidate["domain"])
            source_sequences = int(metadata["SQ"])
        else:
            stock = stockholm(acquire.text_body(source.read_bytes()), family)
            name, row_start, row_end, _ = reference_row(stock, accession, protein["mnemonic"], protein["sequence"],
                                                      *candidate["domain"])
            selected, unique = select_sequences(stock.alignment, name, Selection.sequence_cap)
            metadata, source_sequences = stock.metadata, stock.alignment.size
        target = root / f"{family}.fasta.gz"
        fasta = "".join(f">{name}\n{seq}\n" for name, seq in zip(selected.ids, selected.sequences))
        target.write_bytes(gzip.compress(fasta.encode("ascii"), mtime=0))
        records[family] = dict(url=f"https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/{family}/?annotation=alignment:full&download",
                               source_filename=source.name, sha256=acquire.digest(source),
                               alignment_version=metadata["AC"], clan=metadata.get("CL", ""),
                               source_sequences=source_sequences, unique_sequences=unique,
                               selected_sequences=selected.size, selected_sha256=acquire.digest(target),
                               length=selected.length, reference_row=name, row_start=row_start, row_end=row_end)
    acquire.write_json(root / "alignment_sources.json", records)


def read_partition(root, path):
    split = json.loads(path.read_text(encoding="utf-8"))
    filenames = ("source_observations.json", "alignment_sources.json")
    require(set(split["source_sha256"]) == set(filenames), "split needs both source checksums")
    for name in filenames:
        require(acquire.digest(root / name) == split["source_sha256"][name], f"split source changed: {name}")
    observations, sources = (json.loads((root / name).read_text(encoding="utf-8")) for name in filenames)
    validation_rows, test_rows = split["validation_families"], split["test_families"]
    validation, test = set(validation_rows), set(test_rows)
    all_families = validation | test
    require(validation and test and len(all_families) == len(validation_rows) + len(test_rows)
            and all_families == observations["families"].keys(),
            "split must assign every full-MSA family once")
    for records, key in ((observations["families"], "uniprot"), (sources, "clan")):
        validation_groups = {records[family][key] for family in validation} - {""}
        test_groups = {records[family][key] for family in test} - {""}
        require(not validation_groups & test_groups, f"split shares a {key} across validation and test")
    return validation, test


@dataclass(frozen=True)
class VerifiedFamily:
    alignment: Alignment
    metadata: dict
    reference: np.ndarray
    labels: np.ndarray
    positions: list[dict]
    gap_fraction: float


def load_verified_families(root, selected=None):
    observations = json.loads((root / "source_observations.json").read_text(encoding="utf-8"))
    sources = json.loads((root / "alignment_sources.json").read_text(encoding="utf-8"))
    families = {family: row for family, row in observations["families"].items()
                if selected is None or family in selected}
    accessions = {row["uniprot"] for row in families.values()}
    proteins = {accession: observations["proteins"][accession] for accession in accessions}
    for protein in proteins.values():
        pdb = protein["pdb"]
        structure = root / f"{pdb}.cif.gz"
        require(acquire.digest(structure) == protein["structure_sha256"], f"structure checksum mismatch: {pdb}")
        with gzip.open(structure, "rt", encoding="utf-8") as handle:
            require(handle.readline().strip().lower() == f"data_{pdb}" and
                    any(line.startswith("_exptl.method") and "X-RAY DIFFRACTION" in line for line in handle),
                    f"unexpected structure or experiment: {pdb}")
    mapped = {acc: map_observations(protein, acc) for acc, protein in proteins.items()}
    cases = []
    assigned = set()
    for family, candidate in sorted(families.items()):
        accession = candidate["uniprot"]
        start, end = candidate["domain"]
        protein = proteins[accession]
        source = sources[family]
        fasta = root / f"{family}.fasta.gz"
        require(acquire.digest(fasta) == source["selected_sha256"], f"changed selected alignment: {family}")
        with gzip.open(fasta, "rt", encoding="ascii") as handle:
            alignment = read_fasta(handle)
        require(alignment.size == source["selected_sequences"] and alignment.length == source["length"] and
                alignment.ids[0] == source["reference_row"] and len(set(alignment.sequences)) == alignment.size,
                f"selected alignment dimensions or reference differ: {family}")
        require(Selection.minimum_sequences <= alignment.size <= Selection.sequence_cap,
                f"selected sequence count outside cohort policy: {family}")
        columns = residue_columns(alignment.sequences[0], source["row_start"], source["row_end"], protein["sequence"])
        reference_columns = {col for pos, col in columns.items() if start <= pos <= end}
        positives = {pos: result for pos, result in mapped[accession].items() if start <= pos <= end}
        require(positives and positives.keys() <= columns.keys(), f"unmapped reference positives in {family}")
        assigned.update((accession, pos) for pos in positives)
        iid = f"{accession}_{family}_{start}-{end}"
        positions = [dict(site, instance_id=iid, family_id=family, column=columns[pos])
                     for pos, site in sorted(positives.items())]
        coordinates = np.arange(1, alignment.length + 1)
        label_mask = np.isin(coordinates, [columns[pos] for pos in positives])
        reference_mask = np.isin(coordinates, sorted(reference_columns))
        gap_fraction = sum(sum(seq.count(c) for c in AMINO_GAPS) for seq in alignment.sequences) / (alignment.size * alignment.length)
        metadata = dict(family_id=family, instance_id=iid, uniprot=accession, pdb=protein["pdb"],
                        domain_start=start, domain_end=end, alignment_version=source["alignment_version"],
                        clan=source["clan"], source_sequences=source["source_sequences"],
                        selected_sequences=alignment.size, alignment_length=alignment.length)
        cases.append(VerifiedFamily(alignment, metadata, reference_mask, label_mask, positions, gap_fraction))
    outside_domains = {(acc, position) for acc, protein in proteins.items()
                       for position in protein.get("outside_domains", ())}
    require(not any((row["uniprot"], pos) in outside_domains
                    for row in families.values() for pos in range(row["domain"][0], row["domain"][1] + 1)),
            "an outside-domain annotation falls within a selected Pfam domain")
    require(assigned | outside_domains == {(acc, pos) for acc, sites in mapped.items() for pos in sites},
            "some verified residues are missing from the selected domains or their recorded exclusions")
    return cases


def replay(root, output, settings, full_directory=None, *, split=None):
    observation_file = root / "source_observations.json"
    if full_directory:
        observations = json.loads(observation_file.read_text(encoding="utf-8"))
        save_selections(root, full_directory, observations)
    test = read_partition(root, split)[1] if split is not None else None
    cases = load_verified_families(root, test)
    frozen, context, _ = load_settings(settings)
    column = load_column_parameters(settings)
    rows, families, positions = [], [], []
    for case in cases:
        family, iid = (case.metadata[key] for key in ("family_id", "instance_id"))
        positions.extend(case.positions)
        for gap in GAPS:
            valid, methods = score_methods(case.alignment, gap, frozen, context, column_parameters=column)
            common = valid & case.reference & np.logical_and.reduce([np.isfinite(values) for values in methods.values()])
            labels = case.labels[common]
            positive_count, background = int(labels.sum()), int((~labels).sum())
            require(positive_count and background, f"no positive or background columns: {family} at {gap}")
            families.append(dict(case.metadata, gap_threshold=gap, verified_residues=len(case.positions),
                                 positive_columns=positive_count, background_columns=background,
                                 mean_gap_fraction=case.gap_fraction))
            for method, values in methods.items():
                scores, _ = rank_metrics(np.round(values[common], 12), labels)
                rows.append(dict(family_id=family, replicate_id=iid, method=method, gap_threshold=gap,
                                 positive_columns=positive_count, background_columns=background,
                                 positive_prevalence=positive_count / len(labels), **scores))
    summaries, paired = [], []
    contrasts = {f"{a} - {b}": ((a, 1), (b, -1)) for a, b in combinations(sorted({r["method"] for r in rows}), 2)}
    targets = ("auroc_vs_unannotated", "auprc_vs_unannotated", "recall_at_5pct", "recall_at_10pct",
               "apparent_precision_at_5pct", "apparent_precision_at_10pct", "mean_positive_rank_percentile")
    family_protein = {case.metadata["family_id"]: case.metadata["uniprot"] for case in cases}
    for gap in GAPS:
        group = [r for r in rows if r["gap_threshold"] == gap]
        for method in sorted({r["method"] for r in group}):
            for metric in METRICS:
                blocks = defaultdict(list)
                for row in group:
                    if row["method"] == method:
                        blocks[family_protein[row["family_id"]]].append(row[metric])
                values = [value for block in blocks.values() for value in block]
                low, high = protein_block_interval(blocks)
                summaries.append(dict(gap_threshold=gap, method=method, metric=metric, n_families=len(values),
                                      n_reference_protein_blocks=len(blocks),
                                      family_macro_mean=float(np.mean(values)), ci_low=low, ci_high=high))
        details, comparisons = paired_rows(group, targets, contrasts)
        contrast_blocks = defaultdict(lambda: defaultdict(list))
        for row in details:
            if np.isfinite(row["delta"]):
                key = row["contrast"], row["metric"]
                contrast_blocks[key][family_protein[row["family_id"]]].append(row["delta"])
        for row in comparisons:
            blocks = contrast_blocks[row["contrast"], row["metric"]]
            low, high = protein_block_interval(blocks)
            paired.append(dict(row, gap_threshold=gap, ci_low=low, ci_high=high,
                               n_reference_protein_blocks=len(blocks)))
    for name, table in (("family_coverage", families), ("verified_coordinates", positions),
                        ("metrics_by_family", rows), ("method_summary", summaries), ("pairwise_comparison", paired)):
        write_table(output / f"{name}.tsv", table, tuple(table[0]))
    metadata = dict(
        status="passed", source_type="bounded_browse_verified_cohort", families=len(cases),
        reference_proteins=len(set(family_protein.values())),
        verified_residues=len({(row["uniprot"], row["uniprot_position"]) for row in positions}),
        methods=len({r["method"] for r in rows}),
        gap_thresholds=GAPS, sequence_selection_seed=SELECTION_SEED, bootstrap_seed=BOOTSTRAP_SEED,
        bootstrap_draws=BOOTSTRAP_SAMPLES, bootstrap_unit="reference_uniprot_accession",
        observations_sha256=acquire.digest(observation_file),
        frozen_parameters_sha256=acquire.digest(settings))
    if split is not None:
        metadata.update(split_sha256=acquire.digest(split), test_families=sorted(test))
    acquire.write_json(output / "validation_summary.json", metadata)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=acquire.DATA)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--parameters", type=Path)
    parser.add_argument("--split", type=Path, help="evaluate only the test families in this partition")
    parser.add_argument("--full-alignments", type=Path, help="directory of the downloaded PFxxxxx.full.sto.gz files")
    args = parser.parse_args()
    if args.split and (args.output is None or args.parameters is None):
        parser.error("--split requires an explicit output directory and frozen parameter file")
    replay(args.data, args.output or RESULTS, args.parameters or DEFAULT_SETTINGS, args.full_alignments,
           split=args.split)


if __name__ == "__main__":
    main()
