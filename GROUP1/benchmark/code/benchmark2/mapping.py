"""Join explicit author coordinates, UniProt residues and Stockholm columns."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
import re
from xml.etree import ElementTree

from baseline.column_wise_scoring import Alignment, AMINO_ACIDS, GAPS


AA3 = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
               AMINO_ACIDS))
ROW_ID = re.compile(r"([^\s/]+)/(\d+)-(\d+)")
AUTH_NUMBER = re.compile(r"(-?\d+)([A-Za-z]?)")


class MappingFailure(ValueError):
    def __init__(self, status, detail=""):
        super().__init__(detail)
        self.status = status


def amino_acid(value):
    value = str(value or "").upper()
    return value if len(value) == 1 and value in AMINO_ACIDS else AA3.get(value)


def author_number(value):
    match = AUTH_NUMBER.fullmatch(str(value).strip())
    return (int(match[1]), match[2].upper()) if match else None


def integer_coordinate(value):
    return int(value) if str(value).isascii() and str(value).isdecimal() and int(value) > 0 else None


@lru_cache(maxsize=24)
def structure_index(listing_text, xml):
    import json

    listing = json.loads(listing_text)
    structures = defaultdict(list)
    for molecule in listing["molecules"]:
        for chain in molecule["chains"]:
            for residue in chain["residues"]:
                if residue.get("observed_ratio") == 0:
                    continue
                insertion = residue.get("author_insertion_code") or ""
                number = author_number(f"{residue['author_residue_number']}{insertion.strip()}")
                if number is not None:
                    key = (chain["chain_id"], number)
                    structures[key].append((chain["struct_asym_id"], residue["residue_number"],
                                            residue["residue_name"]))

    links = defaultdict(list)
    root = ElementTree.fromstring(xml)
    for element in root.iter():
        element.tag = element.tag.rsplit("}", 1)[-1]
    for residue in root.iter("residue"):
        xrefs = residue.findall("crossRefDb")
        flags = {x.text.strip().lower().replace("_", " ") for x in residue.findall("residueDetail") if x.text}
        for pdb in (ref.attrib for ref in xrefs if ref.get("dbSource") == "PDB"):
            number = author_number(pdb.get("dbResNum"))
            if number is None:
                continue
            for protein in (ref.attrib for ref in xrefs if ref.get("dbSource") == "UniProt"):
                position = integer_coordinate(protein["dbResNum"])
                if position is not None:
                    key = (pdb.get("dbChainId"), number, protein["dbAccessionId"])
                    links[key].append((position, pdb.get("dbResName"), protein.get("dbResName"), flags))
    return structures, links


def pdb_to_uniprot(chain, accession, sequence, direct, structure):
    """Require an observed, identity-consistent structural residue and unique SIFTS coordinate."""
    number = author_number(chain.get("auth_resid"))
    if number is None:
        raise MappingFailure("unmapped_invalid_author_number")
    if chain.get("insertion_code") and not number[1]:
        number = (number[0], str(chain["insertion_code"]).strip().upper())
    author_chain = chain.get("chain_name")
    structures, links = structure
    coordinates = set(structures.get((author_chain, number), []))
    if not coordinates:
        raise MappingFailure("unmapped_missing_structure_residue")
    if len(coordinates) != 1:
        raise MappingFailure("unmapped_ambiguous", "multiple label coordinates")
    label_chain, label_position, pdb_code = coordinates.pop()
    mappings = links.get((author_chain, number, accession), [])
    if not mappings:
        raise MappingFailure("unmapped_missing_sifts")
    if len({tuple(row[:3]) for row in mappings}) != 1:
        raise MappingFailure("unmapped_ambiguous", "conflicting SIFTS residues")
    if any("not observed" in row[3] for row in mappings):
        raise MappingFailure("unmapped_missing_structure_residue", "SIFTS Not_Observed")
    position, sifts_pdb, sifts_protein, _ = mappings[0]
    if any(any(word in flag for word in ("mutation", "modified"))
           for row in mappings for flag in row[3]):
        raise MappingFailure("unmapped_modified_or_mutated", ", ".join(sorted(set().union(*(r[3] for r in mappings)))))
    expected = amino_acid(chain.get("code"))
    if not expected or any(amino_acid(code) is None for code in (pdb_code, sifts_pdb)):
        raise MappingFailure("unmapped_modified_or_noncanonical", str(pdb_code))
    identity = [amino_acid(pdb_code), amino_acid(sifts_pdb), amino_acid(sifts_protein),
                sequence[position - 1] if position <= len(sequence) else None]
    if direct:
        positions = {integer_coordinate(row.get("resid")) for row in direct}
        positions.discard(None)
        if len(positions) > 1:
            raise MappingFailure("unmapped_ambiguous", "conflicting M-CSA UniProt positions")
        if positions and positions != {position}:
            raise MappingFailure("unmapped_coordinate_conflict", f"M-CSA {positions}; SIFTS {position}")
        identity.extend(amino_acid(row["code"]) for row in direct if row.get("code"))
    else:
        positions = set()
    if any(code != expected for code in identity):
        raise MappingFailure("unmapped_sequence_mismatch", f"expected {expected}; observed {identity}")
    return dict(uniprot_position=position, amino_acid=expected, label_asym_id=label_chain,
                label_seq_id=label_position, author_insertion_code=number[1],
                structure_status="mapped_exact" if positions else "mapped_sifts")


@dataclass(frozen=True)
class Stockholm:
    alignment: Alignment
    annotations: dict
    metadata: dict


def stockholm(text, family):
    rows, annotations, metadata = defaultdict(list), {}, {}
    lines = iter(text.splitlines())
    if not next(lines, "").startswith("# STOCKHOLM 1."):
        raise ValueError("missing Stockholm header")
    for line in lines:
        if line.strip() == "//":
            break
        if line.startswith("#=GF "):
            _, key, value = line.split(maxsplit=2)
            metadata.setdefault(key, value.rstrip())
        elif line.startswith("#=GS "):
            _, row, key, value = line.split(maxsplit=3)
            if key == "AC":
                annotations[row] = value.strip().split("/")[0].split(".")[0]
        elif line and not line.startswith("#") and line.strip():
            row, fragment = line.split()
            rows[row].append(fragment.replace(".", "-").upper())
    else:
        raise ValueError("truncated Stockholm alignment")
    if any(line.strip() for line in lines) or metadata.get("AC", "").split(".")[0] != family:
        raise ValueError(f"expected a single Stockholm alignment for {family}")
    alignment = Alignment(tuple(rows), tuple("".join(sequence) for sequence in rows.values()))
    if "SQ" in metadata and int(metadata["SQ"]) != alignment.size:
        raise ValueError(f"Stockholm sequence count mismatch for {family}")
    return Stockholm(alignment, annotations, metadata)


def domains(hits, accession):
    result = {}
    for hit in hits:
        meta = hit["metadata"]
        family = meta["accession"]
        if re.fullmatch(r"PF\d{5}", family) is None:
            raise ValueError(f"invalid Pfam accession: {family}")
        for protein in hit["proteins"]:
            if protein["accession"].upper() != accession:
                continue
            for location in protein["entry_protein_locations"]:
                fragments = location["fragments"]
                if len(fragments) != 1 or fragments[0].get("dc-status") != "CONTINUOUS":
                    yield family, None, None, meta
                    continue
                frag = fragments[0]
                start, end = integer_coordinate(frag["start"]), integer_coordinate(frag["end"])
                if not start or not end or start > end:
                    raise ValueError(f"invalid Pfam domain coordinates: {family} {accession}")
                result[family, start, end] = meta
    for (family, start, end), meta in sorted(result.items()):
        yield family, start, end, meta


def residue_columns(aligned, start, end, sequence):
    columns = [column for column, aa in enumerate(aligned, start=1) if aa not in GAPS]
    if (not 1 <= start <= end <= len(sequence) or len(columns) != end - start + 1 or
            "".join(aligned[column - 1] for column in columns) != sequence[start - 1:end]):
        raise MappingFailure("unmapped_sequence_mismatch", "Stockholm row and UniProt interval differ")
    return dict(zip(range(start, end + 1), columns))


def reference_row(stock, accession, mnemonic, sequence, domain_start, domain_end):
    candidates, mismatches = [], []
    for row, aligned in zip(stock.alignment.ids, stock.alignment.sequences):
        parsed = ROW_ID.fullmatch(row)
        if not parsed:
            continue
        tag, start, end = parsed[1], int(parsed[2]), int(parsed[3])
        identifiers = set(tag.split("|")) | {stock.annotations.get(row)}
        if accession not in identifiers and mnemonic not in identifiers - {None, ""}:
            continue
        overlap = min(end, domain_end) - max(start, domain_start) + 1
        if overlap < .8 * max(end - start + 1, domain_end - domain_start + 1):
            continue
        try:
            columns = residue_columns(aligned, start, end, sequence)
        except MappingFailure:
            mismatches.append(row)
            continue
        candidates.append((row, start, end, columns))
    exact = [candidate for candidate in candidates if candidate[1:3] == (domain_start, domain_end)]
    candidates = exact or candidates
    if len(candidates) == 1:
        return candidates[0]
    if candidates:
        raise MappingFailure("unmapped_ambiguous", ", ".join(row[0] for row in candidates))
    if mismatches:
        raise MappingFailure("unmapped_sequence_mismatch", ", ".join(mismatches))
    raise MappingFailure("unmapped_missing_alignment_sequence")
