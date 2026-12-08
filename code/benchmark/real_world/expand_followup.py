"""Extend the verified M-CSA/Pfam cohort from audited public source snapshots."""

import argparse
import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from baseline.scoring_methods.rvne import site_profiles
from . import acquire
from .build_dataset import Selection, write_table
from .replay_followup import load_verified_families, read_partition, save_selections
from .validate_dataset import require


def expand(base, additions_file, full_directory, structures, output):
    output = output.resolve()
    require(not output.exists(), f"output already exists: {output}")
    source_names = ("source_observations.json", "alignment_sources.json")
    observations, sources = (json.loads((base / name).read_text(encoding="utf-8")) for name in source_names)
    additions = json.loads(additions_file.read_text(encoding="utf-8"))
    for key in ("proteins", "families"):
        require(not observations[key].keys() & additions[key].keys(), f"expansion repeats existing {key}")
    validation, test = read_partition(base, base / "benchmark2_split.json")

    # Stage the complete cohort and verify it before publishing the directory.
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="pfam_expansion_", dir=output.parent) as staging:
        stage = Path(staging) / "cohort"
        stage.mkdir()
        for protein in observations["proteins"].values():
            filename = f"{protein['pdb']}.cif.gz"
            copyfile(base / filename, stage / filename)
        for protein in additions["proteins"].values():
            filename = f"{protein['pdb']}.cif.gz"
            source = structures / f"{protein['pdb'].upper()}.cif.gz"
            if not source.is_file():
                source = structures / filename
            copyfile(source, stage / filename)
            protein["structure_sha256"] = acquire.digest(stage / filename)
        for family in observations["families"]:
            filename = f"{family}.fasta.gz"
            copyfile(base / filename, stage / filename)

        save_selections(stage, full_directory, additions)
        new_sources = json.loads((stage / "alignment_sources.json").read_text(encoding="utf-8"))
        sources.update(new_sources)
        acquire.write_json(stage / "alignment_sources.json", sources)
        for key in ("proteins", "families"):
            observations[key].update(additions[key])
        observations.update(cohort="expanded verified full-MSA cohort", expansion_source_sha256=acquire.digest(additions_file),
                            expansion_mcsa_urls=[additions["catalogue_url"], additions["supplemental_catalogue_url"]])
        acquire.write_json(stage / "source_observations.json", observations)
        validation.update(additions["validation_families"])
        test.update(additions["test_families"])
        partition = dict(
            validation_families=sorted(validation), test_families=sorted(test),
            source_sha256={name: acquire.digest(stage / name) for name in source_names},
            selection_rule="Preserve the original split and preassign the new reference proteins before scoring.",
        )
        split_path = stage / "benchmark2_split.json"
        acquire.write_json(split_path, partition)
        read_partition(stage, split_path)

        rows = []
        for case in load_verified_families(stage):
            family = case.metadata["family_id"]
            eligible = site_profiles(case.alignment, Selection.gap_threshold).valid & case.reference
            positives = case.labels[eligible]
            require(positives.any() and not positives.all(), f"invalid site coverage in {family}")
            rows.append(dict(split="validation" if family in validation else "test", **case.metadata,
                             gap_threshold=Selection.gap_threshold, verified_in_domain=len(case.positions),
                             positive_columns=int(positives.sum()), background_columns=int((~positives).sum())))
        write_table(stage / "cohort_coverage.tsv", rows, tuple(rows[0]))
        stage.rename(output)
    print(f"Verified {len(rows)} full-MSA family instances in {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=acquire.DATA)
    parser.add_argument("--additions", type=Path, default=acquire.DATA / "expansion_observations.json")
    parser.add_argument("--full-alignments", type=Path, default=acquire.DATA / "raw" / "full_alignments")
    parser.add_argument("--structures", type=Path, required=True, help="directory with the new reference mmCIFs")
    parser.add_argument("--output", type=Path, default=acquire.DATA / "expanded_v2")
    args = parser.parse_args()
    expand(args.base, args.additions, args.full_alignments, args.structures, args.output)


if __name__ == "__main__":
    main()
