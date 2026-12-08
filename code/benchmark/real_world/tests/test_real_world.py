import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from xml.etree import ElementTree

import numpy as np

from benchmark.real_world import acquire
from benchmark.real_world.build_dataset import POLICY, Selection, build, read_table
from benchmark.real_world.evaluate import evaluate, rank_metrics
from benchmark.real_world.mapping import (MappingFailure, pdb_to_uniprot, reference_row,
                                          stockholm, structure_index)
from benchmark.real_world.plot import plot
from benchmark.real_world.validate_dataset import validate
from benchmark.run_expansion import DEFAULT_SETTINGS


ACCESSION = "P12345"
PROTEIN = "MADEKLMRV"
CHAIN = dict(chain_name="X", assembly_chain_name="XA", assembly=1, pdb_id="1abc",
             auth_resid="101A", resid=42, code="Asp", is_reference=True)
DIRECT = [dict(uniprot_id=ACCESSION, resid=3, code="Asp", is_reference=True)]
ALIGNMENT = """# STOCKHOLM 1.0
#=GF AC PF12345.3
#=GF DE Test domain
#=GF SQ 5
#=GS TEST_PROT/2-8 AC P12345.4
TEST_PROT/2-8 -AD.EKLMR-
OTHER_A/1-8   AADAEKLMR-
OTHER_B/1-8   -ADGEKLMRK
OTHER_C/1-9   AAEGEQLMR-
OTHER_D/1-9   MVDGTRLMR-
//
"""
LISTING = dict(molecules=[dict(chains=[
    dict(chain_id=auth, struct_asym_id=label, residues=[dict(author_residue_number=101,
         author_insertion_code=insertion, residue_number=7, residue_name="ASP")])
    for auth, label, insertion in [("X", "A", "A"), ("Y", "B", "A"), ("X", "A", "")]
])])
XML = """<entry xmlns="urn:sifts"><entity><segment><listResidue>
<residue><crossRefDb dbSource="PDB" dbChainId="X" dbResNum="101A" dbResName="ASP"/>
<crossRefDb dbSource="UniProt" dbAccessionId="P12345" dbResNum="3" dbResName="D"/></residue>
<residue><crossRefDb dbSource="PDB" dbChainId="Y" dbResNum="101A" dbResName="ASP"/>
<crossRefDb dbSource="UniProt" dbAccessionId="P12345" dbResNum="8" dbResName="D"/>
<residueDetail>Not_Observed</residueDetail></residue>
</listResidue></segment></entity></entry>"""


def page(results, count=None, following=None):
    return dict(count=len(results) if count is None else count, results=results, next=following)


class MappingTests(unittest.TestCase):
    def test_structure_coordinates_and_failures(self):
        index = structure_index(acquire.json_text(LISTING), XML)
        mapped = pdb_to_uniprot(CHAIN, ACCESSION, PROTEIN, DIRECT, index)
        self.assertEqual((mapped["uniprot_position"], mapped["label_asym_id"], mapped["label_seq_id"],
                          mapped["author_insertion_code"]), (3, "A", 7, "A"))
        self.assertEqual(pdb_to_uniprot(CHAIN, ACCESSION, PROTEIN, [], index)["structure_status"], "mapped_sifts")
        for chain, sequence, expected in (
            (dict(CHAIN, chain_name="Y"), PROTEIN, "unmapped_missing_structure_residue"),
            (dict(CHAIN, auth_resid="101"), PROTEIN, "unmapped_missing_sifts"),
            (dict(CHAIN, auth_resid="102A"), PROTEIN, "unmapped_missing_structure_residue"),
            (CHAIN, PROTEIN.replace("D", "E"), "unmapped_sequence_mismatch"),
        ):
            with self.assertRaises(MappingFailure) as failure:
                pdb_to_uniprot(chain, ACCESSION, sequence, DIRECT, index)
            self.assertEqual(failure.exception.status, expected)

    def test_alignment_reference_and_ties(self):
        stock = stockholm(ALIGNMENT, "PF12345")
        row, start, end, columns = reference_row(stock, ACCESSION, "TEST_PROT", PROTEIN, 2, 8)
        self.assertEqual((row, start, end, columns[2], columns[4], columns[8]), ("TEST_PROT/2-8", 2, 8, 2, 5, 9))
        with self.assertRaisesRegex(MappingFailure, "TEST_PROT/2-8") as mismatch:
            reference_row(stock, ACCESSION, "TEST_PROT", "MAEEKLMRV", 2, 8)
        self.assertEqual(mismatch.exception.status, "unmapped_sequence_mismatch")
        with self.assertRaises(MappingFailure) as absent:
            reference_row(stock, "Q12345", "", PROTEIN, 2, 8)
        self.assertEqual(absent.exception.status, "unmapped_missing_alignment_sequence")
        duplicate = ALIGNMENT.replace("SQ 5", "SQ 6").replace("//", "P12345/2-8 -AD.EKLMR-\n//")
        with self.assertRaises(MappingFailure) as ambiguous:
            reference_row(stockholm(duplicate, "PF12345"), ACCESSION, "TEST_PROT", PROTEIN, 2, 8)
        self.assertEqual(ambiguous.exception.status, "unmapped_ambiguous")
        values, ranks = rank_metrics(np.ones(10), np.array([True] + [False] * 9))
        self.assertEqual(values["apparent_precision_at_5pct"], .1)
        self.assertEqual(values["recall_at_5pct"], .1)
        self.assertEqual(values["auroc_vs_unannotated"], .5)
        self.assertTrue(np.all(ranks == 5.5))


class AcquisitionTests(unittest.TestCase):
    def test_next_link_and_truncation(self):
        class Cache:
            def json(self, path, url):
                if "page=2" in url:
                    return page([2], 2)
                return page([1], 2, "?page=2")

        url = "https://example.org/records/?format=json"
        self.assertEqual(list(acquire.pages(Cache(), "test", url)), [1, 2])
        with patch.object(Cache, "json", return_value=page([1], 2)):
            with self.assertRaisesRegex(ValueError, "incomplete pagination"):
                list(acquire.pages(Cache(), "test", url))
        with patch.object(Cache, "json", return_value=page([1], 2, url)):
            with self.assertRaisesRegex(ValueError, "pagination loop"):
                list(acquire.pages(Cache(), "test", url))

    def test_evidence_scope_and_classification(self):
        policy = json.loads(POLICY.read_text(encoding="utf-8"))
        reaction = dict(mechanisms=[dict(mechanism_id=1, references=[
            dict(pubmed_id="42", evidence_types=["computational experiment", "new label"])])])
        entry = dict(reaction=reaction)
        evidence = acquire.evidence_references(entry, {}, policy)
        self.assertFalse(acquire.experimental(evidence))
        self.assertEqual(evidence[0]["scope"], "mechanism")
        self.assertEqual(evidence[0]["classes"], ["computational", "other_or_uncertain"])
        reaction["mechanisms"][0]["references"][0]["evidence_types"].append("direct assay evidence")
        self.assertTrue(acquire.experimental(acquire.evidence_references(entry, {}, policy)))


class WorkflowTests(unittest.TestCase):
    def test_cached_build_validation_and_evaluation(self):
        residues = [dict(mcsa_id=i, residue_chains=[CHAIN], residue_sequences=DIRECT,
                         roles=[dict(function_type="reactant")]) for i in (1, 2, 3)]
        residues[2] = dict(residues[2], residue_chains=[dict(CHAIN, auth_resid="102", resid=8)])
        references = [dict(pubmed_id="1234", evidence_types=["inferred from mutant phenotype"])]
        entries = [dict(mcsa_id=i, enzyme_name="Test enzyme", reference_uniprot_id=ACCESSION,
                        is_reference_uniprot_id=True, reaction=dict(mechanisms=[dict(references=references)]),
                        residues=[residues[i - 1]]) for i in (1, 2, 3)]
        protein = dict(entryType="UniProtKB reviewed (Swiss-Prot)", primaryAccession=ACCESSION,
                       uniProtkbId="TEST_PROT", sequence=dict(value=PROTEIN), features=[
            dict(type="Active site", location=dict(start=dict(value=3, modifier="EXACT"),
                 end=dict(value=3, modifier="EXACT")), evidences=[dict(evidenceCode="ECO:0000269")])])
        membership = dict(metadata=dict(accession="PF12345", name="Test", type="domain"),
                          proteins=[dict(accession=ACCESSION.lower(), entry_protein_locations=[
                              dict(fragments=[{"start": 2, "end": 8, "dc-status": "CONTINUOUS"}])])])

        def fetch(url, _limit):
            responses = {
                "/api/entries/": page(entries), "/api/residues/": residues,
                "/uniprotkb/P12345.json": protein, "/entry/pfam/protein/uniprot/P12345/": page([membership]),
                "/summary/1abc": {"1abc": [dict(experimental_method=["X-ray diffraction"])]},
                "/residue_listing/1abc": {"1abc": LISTING}, "/1abc.xml.gz": XML,
                "/1ABC.cif.gz": "data_1ABC\n", "alignment:seed": ALIGNMENT,
            }
            if "alignment:full" in url:
                return b"", dict(status="missing", http_status=404, headers={})
            _, value = next((fragment, value) for fragment, value in responses.items() if fragment in url)
            return (value if isinstance(value, str) else json.dumps(value)).encode(), dict(status="ok", http_status=200, headers={})

        policy = json.loads(POLICY.read_text(encoding="utf-8"))
        with TemporaryDirectory() as scratch:
            root = Path(scratch)
            with patch.object(acquire, "fetch", side_effect=fetch):
                counts = build(root, acquire.Snapshot(root / "raw"), (1, 2, 3), policy, Selection(), {})
            self.assertEqual((counts["instances"], counts["mapped_source_annotations"],
                              counts["mapped_accession_positions"]), (1, 2, 1))
            before = (root / "manifests/dataset_manifest.json").read_bytes()
            build(root, acquire.Snapshot(root / "raw", True), (1, 2, 3), policy, Selection(), {})
            self.assertEqual(before, (root / "manifests/dataset_manifest.json").read_bytes())
            self.assertEqual(validate(root)["positive_columns"], 1)
            self.assertEqual(len(read_table(root / "manifests/residue_labels.tsv")), 2)
            self.assertIn("unmapped_missing_structure_residue", {
                row["mapping_status"] for row in read_table(root / "manifests/mapping_audit.tsv")})
            output = root / "results"
            self.assertEqual(evaluate(root, output, DEFAULT_SETTINGS)["status"], "passed")
            rows = read_table(output / "metrics_by_instance.tsv")
            primary = [row for row in rows if row["subset"] == "all_catalytic" and row["gap_threshold"] == "0.3"]
            self.assertEqual(len(primary), 11)
            self.assertEqual({row["positive_columns"] for row in primary}, {"1"})
            self.assertEqual({row["metric_status"] for row in primary}, {"valid"})
            replay = root / "replay"
            evaluate(root, replay, DEFAULT_SETTINGS)
            self.assertTrue(all(path.read_bytes() == (replay / path.name).read_bytes() for path in output.iterdir()))
            plot(root, output)
            self.assertEqual(len(list(output.glob("*.svg"))), 4)
            for result in output.glob("*.svg"):
                ElementTree.parse(result)
            (root / "manifests/residue_labels.tsv").write_text("damaged", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                validate(root)


if __name__ == "__main__":
    unittest.main()
