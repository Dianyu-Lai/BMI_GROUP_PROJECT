"""Build a reference-screened validation subset of the Capra–Singh CSA archive."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import tarfile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np

from baseline.column_wise_scoring import Alignment, GAPS, read_fasta
from baseline.existing_methods import site_profiles
from benchmark.code.benchmark2.build_dataset import Selection, select_sequences
from benchmark.code.storage import fingerprint
from .independent import REAL_DATASET


SOURCE = "https://compbio.cs.princeton.edu/conservation/conservation_data.tar.gz"
TEST_ROOT = REAL_DATASET.parents[1] / "real_world" / "mcsa_pfam"
SAMPLE_SEED = 2072
SIZE = 24


def ungap(sequence):
    return sequence.replace("-", "").replace(".", "")


def sequence_overlap(query, target):
    """Identity, paired coverage of query, and paired length of a local alignment."""
    query = query.encode("ascii")
    target = np.frombuffer(target.encode("ascii"), dtype=np.uint8)
    scores = np.zeros((len(query) + 1, len(target) + 1), dtype=np.int32)
    offset = 2 * np.arange(len(target))
    for i, residue in enumerate(query, 1):
        match = np.where(target == residue, 2, -1)
        diagonal = scores[i - 1, :-1] + match
        vertical = scores[i - 1, 1:] - 2
        row = np.maximum(np.maximum(diagonal, vertical), 0)
        scores[i, 1:] = np.maximum.accumulate(row + offset) - offset
    i, j = np.unravel_index(np.argmax(scores), scores.shape)
    identical = paired = length = 0
    while scores[i, j] > 0:
        length += 1
        same = query[i - 1] == target[j - 1]
        if scores[i, j] == scores[i - 1, j - 1] + (2 if same else -1):
            identical += int(same)
            paired += 1
            i, j = i - 1, j - 1
        elif scores[i, j] == scores[i - 1, j] - 2:
            i -= 1
        else:
            j -= 1
    return (identical / length if length else 0., paired / len(query), paired)


def close_match(query, target):
    identity, coverage, length = sequence_overlap(query, target)
    return identity >= .40 and (coverage >= .70 or length >= 100)


def clustal(text):
    rows = defaultdict(list)
    for line in text.splitlines()[1:]:
        if line and not line[0].isspace():
            name, fragment, *_ = line.split()
            rows[name].append(fragment)
    return Alignment(tuple(rows), tuple("".join(fragments) for fragments in rows.values()))


def read_archive(path):
    alignments, annotations = {}, {}
    with tarfile.open(path, "r|gz") as archive:
        for member in archive:
            name = PurePosixPath(member.name)
            if member.isfile() and name.parent.name == "cat_sites" and name.suffix == ".cat_sites":
                annotations[name.stem] = [tuple(map(int, line.split())) for line in
                                          archive.extractfile(member).read().decode("ascii").splitlines() if line]
            elif member.isfile() and name.parent.name == "csa_hssp":
                if name.stem in annotations:
                    alignments[name.stem] = archive.extractfile(member).read().decode("ascii")
                elif name.name == "cluster95.dat":
                    clusters = [line.split() for line in
                                archive.extractfile(member).read().decode("ascii").splitlines() if line.strip()]
    return alignments, annotations, [[PurePosixPath(name).stem for name in cluster] for cluster in clusters]


def reference_panel(root):
    observations = json.loads((root / "source_observations.json").read_text(encoding="utf-8"))
    proteins = observations["proteins"]
    pilot = (root / "P56868.fasta").read_text(encoding="ascii").splitlines()[1]
    panel = {accession: row["sequence"] for accession, row in proteins.items()}
    panel.update(P56868=pilot, PF01177=pilot[2:204])
    ids = set(proteins) | {row["mnemonic"] for row in proteins.values()} | {"P56868", "MURI_AQUPY"}
    for family, row in observations["families"].items():
        first, last = row["domain"]
        panel[family] = proteins[row["uniprot"]]["sequence"][first - 1:last]
        with gzip.open(root / f"{family}.fasta.gz", "rt", encoding="ascii") as handle:
            ids.update(name.split("/")[0].upper() for name in read_fasta(handle).ids)
    pdbs = {row["pdb"].lower() for row in proteins.values()} | {"1b73"}
    return panel, ids, pdbs


def sample(alignments, annotations, clusters, root):
    panel, excluded_ids, excluded_pdbs = reference_panel(root)
    order = lambda name: sha256(f"{SAMPLE_SEED}:{name}".encode()).digest()
    used_pdbs, used_references = set(), []
    cases, rejected = [], Counter()
    for cluster in sorted(clusters, key=lambda names: order(min(names))):
        if any(name[:4] in excluded_pdbs for name in cluster):
            rejected["test_pdb_cluster"] += 1
            continue
        for name in sorted(set(cluster) & alignments.keys(), key=order):
            if name[:4] in used_pdbs:
                rejected["repeated_pdb"] += 1
                continue
            alignment = clustal(alignments[name])
            if any(identifier.split("/")[0].upper() in excluded_ids for identifier in alignment.ids):
                rejected["shared_alignment_identifier"] += 1
                continue
            sequence = ungap(alignment.sequences[0])
            if any(close_match(query, sequence) for query in panel.values()):
                rejected["similar_to_test_reference"] += 1
                continue
            if any(close_match(*sorted((ref, sequence), key=len)) for ref in used_references):
                rejected["similar_to_selected_reference"] += 1
                continue
            alignment, _ = select_sequences(alignment, alignment.ids[0], Selection.sequence_cap)
            labels = dict(annotations[name])
            if set(labels) != set(range(alignment.length)) or set(labels.values()) - {-1, 1}:
                raise ValueError(f"CSA indices or labels do not match {name}")
            positives = sorted(index for index, value in labels.items() if value == 1)
            if any(alignment.sequences[0][index] in GAPS for index in positives):
                raise ValueError(f"CSA label maps to a reference gap in {name}")
            valid = site_profiles(alignment).valid & np.array([aa not in GAPS for aa in alignment.sequences[0]])
            kept = int(valid[positives].sum())
            if alignment.size < Selection.minimum_sequences or not 0 < kept < valid.sum():
                rejected["too_few_sequences_or_one_class"] += 1
                continue
            row = dict(id=name, pdb=name[:4], reference=alignment.ids[0], cluster95=min(cluster),
                       alignment=f"alignments/{name}.fasta", sequences=alignment.size,
                       columns=alignment.length, positive_columns_0based=positives,
                       eligible_positive_columns=kept, eligible_reference_columns=int(valid.sum()))
            cases.append((row, alignment))
            used_pdbs.add(name[:4])
            used_references.append(sequence)
            break
        if len(cases) == SIZE:
            return cases, rejected
    raise ValueError(f"only {len(cases)} validation cases passed the overlap and eligibility checks")


def prepare(archive, root, output):
    alignments, annotations, clusters = read_archive(archive)
    cases, rejected = sample(alignments, annotations, clusters, root)
    manifest = dict(source=SOURCE, source_sha256=fingerprint(archive),
                    citation="Capra and Singh (2007) doi:10.1093/bioinformatics/btm270",
                    source_labeled_alignments=len(alignments), sampling_seed=SAMPLE_SEED,
                    test_panel_files={name: fingerprint(root / name) for name in
                                      ("source_observations.json", "alignment_sources.json", "P56868.fasta",
                                       "PF00394.fasta.gz", "PF00450.fasta.gz", "PF02525.fasta.gz", "PF07732.fasta.gz")},
                    screen_rejections=dict(rejected), cases=[row for row, _ in cases])
    with ZipFile(output, "x") as package:
        for row, alignment in cases:
            fasta = "".join(f">{name}\n{seq}\n" for name, seq in zip(alignment.ids, alignment.sequences))
            package.writestr(ZipInfo(row["alignment"]), fasta, compress_type=ZIP_DEFLATED)
        package.writestr(ZipInfo("manifest.json"), json.dumps(manifest, indent=2) + "\n", compress_type=ZIP_DEFLATED)
    print(f"Saved {len(cases)} screened validation MSAs to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--test-data", type=Path, default=TEST_ROOT)
    parser.add_argument("--output", type=Path, default=REAL_DATASET)
    args = parser.parse_args()
    prepare(args.archive, args.test_data, args.output)


if __name__ == "__main__":
    main()
