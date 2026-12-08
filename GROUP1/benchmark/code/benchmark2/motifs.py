"""Replay the held-out PROSITE short-motif benchmark on the bundled Pfam MSAs."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from baseline.existing_methods import RVNEParameters
from scaw_rvne.scaw import context_from_settings
from ..metrics import average_precision, roc_auc
from ..storage import read_result, read_tsv, write_tsv
from .build_dataset import require
from .evaluate import GAPS, OUTPUT, TEST_DATA, TEST_SETTINGS, score_methods
from .replay import load_verified_families, read_partition


METHODS = {
    "shannon": "Shannon", "kl": "KL", "jsd": "JSD", "blosum62_cost": "BLOSUM62",
    "rvne_shared": "RVNE", "scaw_rvne": "SCAW-RVNE",
}


def motif_window(profile, columns, eligible, start, stop, domain_start, *, reference_axis):
    """Return one-based window bounds and IoU on the axis used by the original panel."""
    if reference_axis:
        # RVNE methods scanned ungapped reference residues with masked scores set to zero.
        width = stop - start
        sums = np.convolve(np.nan_to_num(profile[columns]), np.ones(width), mode="valid")
        first = int(np.argmax(sums))
        overlap = max(0, min(stop, first + width) - max(start, first))
        return first + domain_start, first + domain_start + width - 1, overlap / (2 * width - overlap)

    # Classical baselines scanned MSA columns, averaging only finite scores.
    width = columns[stop - 1] - columns[start] + 1
    kernel = np.ones(width)
    support = np.convolve(np.isfinite(profile), kernel, mode="valid")
    sums = np.convolve(np.nan_to_num(profile), kernel, mode="valid")
    means = np.divide(sums, support, out=np.full(sums.shape, -np.inf), where=support > 0)
    first = int(np.argmax(means))
    predicted = (eligible >= first) & (eligible < first + width)
    truth = (eligible >= columns[start]) & (eligible <= columns[stop - 1])
    overlap = np.count_nonzero(predicted & truth)
    return first + 1, first + width, overlap / np.count_nonzero(predicted | truth)


def evaluate_motifs(root, output):
    annotations = defaultdict(list)
    for row in read_tsv(Path(__file__).with_name("prosite_motifs.tsv")):
        annotations[row["family_id"]].append(row)
    _, test = read_partition(root, root / "benchmark2_split.json")
    require(annotations and annotations.keys() <= test, "motifs must belong to held-out Pfam families")
    cases = load_verified_families(root, annotations.keys())
    family_rows, motif_rows, summary = [], [], []
    for criterion in ("auprc", "auroc"):
        settings = json.loads(read_result(TEST_SETTINGS.format(criterion=criterion)))
        parameters = RVNEParameters(**settings["rvne"])
        context = context_from_settings(settings["context"])
        for case in cases:
            family = case.metadata["family_id"]
            domain_start = case.metadata["domain_start"]
            domain_end = case.metadata["domain_end"]
            columns = np.flatnonzero(case.reference)
            require(len(columns) == domain_end - domain_start + 1, f"incomplete reference domain: {family}")
            target = np.zeros(case.alignment.length, dtype=bool)
            intervals = []
            for motif in annotations[family]:
                start, end = int(motif["start"]), int(motif["end"])
                require(motif["uniprot"] == case.metadata["uniprot"] and domain_start <= start <= end <= domain_end,
                        f"motif outside its reference domain: {family}/{motif['prosite']}")
                first, stop = start - domain_start, end - domain_start + 1
                intervals.append((motif, first, stop))
                target[columns[first:stop]] = True
            valid, profiles = score_methods(case.alignment, GAPS[0], parameters, context,
                                            column_parameters=parameters)
            for method, label in METHODS.items():
                profile = profiles[method]
                eligible = np.flatnonzero(case.reference & valid & np.isfinite(profile))
                values = np.round(profile[eligible], 12).tolist()
                positive = target[eligible].tolist()
                overlaps = []
                reference_axis = method in ("rvne_shared", "scaw_rvne")
                for motif, start, stop in intervals:
                    require(np.any((eligible >= columns[start]) & (eligible <= columns[stop - 1])),
                            f"no scorable residues for motif: {family}/{motif['prosite']}")
                    first, last, iou = motif_window(profile, columns, eligible, start, stop, domain_start,
                                                    reference_axis=reference_axis)
                    overlaps.append(iou)
                    motif_rows.append(dict(motif, tuning=criterion, method=label, iou=iou,
                                           window_axis="uniprot" if reference_axis else "alignment",
                                           predicted_start=first, predicted_end=last,
                                           motif_alignment_start=columns[start] + 1,
                                           motif_alignment_end=columns[stop - 1] + 1))
                family_rows.append(dict(tuning=criterion, family_id=family, method=label,
                                        AUPRC=average_precision(values, positive), AUROC=roc_auc(values, positive),
                                        IoU=float(np.mean(overlaps))))
        for label in METHODS.values():
            rows = [row for row in family_rows if row["tuning"] == criterion and row["method"] == label]
            for metric in ("AUPRC", "AUROC", "IoU"):
                summary.append(dict(Dataset="Motif supplement", Tuning=criterion, Method=label,
                                    Metric=metric, Value=float(np.mean([row[metric] for row in rows]))))

    write_tsv(output / "metrics_by_motif.tsv", motif_rows)
    write_tsv(output / "metrics_by_family.tsv", family_rows)
    write_tsv(output / "motif_summary.tsv", summary)
    print(f"Evaluated {sum(map(len, annotations.values()))} PROSITE motifs in {len(cases)} held-out Pfam families.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=TEST_DATA)
    parser.add_argument("--output", type=Path, default=OUTPUT / "short_motifs")
    args = parser.parse_args()
    try:
        evaluate_motifs(args.data, args.output)
    except (OSError, KeyError, ValueError) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    main()
