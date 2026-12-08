"""Draw dataset QC and family-level score figures from validated outputs."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from benchmark.plot_expansion import dot, heading, panel
from benchmark.plot_rvne import BLUE, GRID, INK, MUTED, TEAL, label, line, svg
from .acquire import DATA
from .build_dataset import read_table
from .evaluate import OUTPUT


NAMES = {"shannon": "Shannon", "kl": "KL", "jsd": "JSD", "blosum62_cost": "BLOSUM62 cost",
         "blosum62_sop": "BLOSUM62 pairs", "clustalw_consensus": "ClustalW consensus",
         "al2co_variance": "AL2CO variance", "adjusted_entropy": "Adjusted entropy",
         "rvne_published": "Published RVNE", "rvne_retuned": "Retuned RVNE", "scaw_rvne": "SCAW-RVNE"}


def bar_list(body, items, left, top, width, caption):
    scale = width / max((value for _, value in items), default=1)
    body.append(label(left, top - 25, caption, size=16, bold=True))
    for index, (name, value) in enumerate(items):
        y = top + 23 * index
        body.extend((label(left, y + 4, name.replace("_", " "), size=11),
                     line(left + 255, y, left + 255 + scale * value, y, TEAL, 10),
                     label(left + 263 + scale * value, y + 4, str(value), size=11)))


def plot(data, results):
    families = read_table(data / "manifests/family_manifest.tsv")
    mappings = read_table(results / "mapping_summary.tsv")
    family_scores = read_table(results / "metrics_by_family.tsv")
    validation = json.loads((results / "validation_summary.json").read_text(encoding="utf-8"))
    primary_gap = validation["primary_gap_threshold"]
    require_data = [row for row in family_scores if float(row["gap_threshold"]) == primary_gap and row["source"] == "mcsa"]
    primary = [row for row in require_data if row["subset"] == "all_catalytic"]
    if not families or not primary:
        raise ValueError("plotting requires validated real-world results")
    summary = f"{len(families)} reference-domain instances across {len({row['pfam'] for row in families})} Pfam families"
    body = heading("Real-world benchmark composition", summary)
    for index, (field, title) in enumerate((("sequence_count", "Selected sequences per MSA"),
                                            ("alignment_length", "Alignment length in columns"),
                                            ("mean_gap_fraction", "Mean gap fraction"),
                                            ("positive_columns", "Mapped catalytic columns per instance"))):
        values = np.array([float(row[field]) for row in families])
        points = np.quantile(values, (0, .25, .5, .75, 1))
        lower, upper = float(values.min()), float(values.max())
        high = upper + (1 if upper == lower else .05 * (upper - lower))
        x, y = panel(body, index, title, ("min", "Q1", "median", "Q3", "max"), "Across instances",
                     (max(0, lower - .05 * (high - lower)), high), tick_digits=2 if field == "mean_gap_fraction" else 0)
        body.extend(dot(x(j), y(value), TEAL, radius=5) for j, value in enumerate(points))
    svg(results / "dataset_composition.svg", 960, 575, body)

    body = heading("Mapping and inclusion audit", "Counts are mapping attempts and candidate exclusions.")
    largest = 0
    for index, category in enumerate(("mapping_attempt", "excluded_candidate")):
        counts = Counter({row["status"]: int(row["count"]) for row in mappings if row["source"] == category})
        items = counts.most_common()
        largest = max(largest, len(items))
        bar_list(body, items, 25 + 490 * index, 116, 145, category.replace("_", " ").capitalize())
    svg(results / "mapping_quality.svg", 985, max(190, 140 + 23 * largest), body)

    total = len(NAMES)
    body = heading("Catalytic residue ranking by method", "Dots show Pfam family means. Dark ticks show family macro means.")
    panels = (("auroc_vs_unannotated", "AUROC vs unannotated"), ("auprc_vs_unannotated", "AUPRC vs unannotated"),
              ("recall_at_5pct", "Recall in top 5%"), ("recall_at_10pct", "Recall in top 10%"))
    for index, (metric, title) in enumerate(panels):
        left, top = 35 + 500 * (index % 2), 115 + (42 + total * 20) * (index // 2)
        body.append(label(left, top - 24, title, size=16, bold=True))
        for j, method in enumerate(NAMES):
            y = top + j * 20
            body.extend((label(left, y + 4, NAMES[method], size=11), line(left + 120, y, left + 425, y, GRID)))
            values = [float(row[metric]) for row in primary if row["method"] == method and row[metric]]
            body.extend(dot(left + 120 + value * 305, y, BLUE, opacity=.45) for value in values)
            if values:
                center = left + 120 + float(np.mean(values)) * 305
                body.append(line(center, y - 5, center, y + 5, INK, 2))
            body.append(label(left + 437, y + 4, f"n={len(values)}", size=10, color=MUTED))
        for tick in (0, .25, .5, .75, 1):
            body.append(label(left + 120 + tick * 305, top + total * 20, str(tick), anchor="middle", size=10))
    svg(results / "method_comparison.svg", 1020, 650, body)

    body = heading("Catalytic role sensitivity", "Role-specific columns exclude other known catalytic annotations from background.")
    roles = ("reactant", "interaction", "spectator", "strict_reactant_interaction")
    role_names = ("Reactant", "Interaction", "Spectator", "Reactant + interaction")
    role_methods = ("rvne_published", "rvne_retuned", "scaw_rvne")
    for index, (metric, title) in enumerate((("recall_at_10pct", "Recall in top 10%"),
                                            ("mean_positive_rank_percentile", "Mean positive rank percentile"))):
        x, y = panel(body, index, title, role_names, "Family means by catalytic role", (0, 1))
        for j, subset in enumerate(roles):
            for k, (method, color) in enumerate(zip(role_methods, (MUTED, BLUE, TEAL))):
                values = [float(row[metric]) for row in require_data if row["subset"] == subset and
                          row["method"] == method and row[metric]]
                if values:
                    pos = x(j + (k - 1) * .15)
                    body.append(dot(pos, y(float(np.mean(values))), color, radius=4))
                    body.append(label(pos, y(float(np.mean(values))) - 8, str(len(values)), size=8, anchor="middle"))
    for index, (method, color) in enumerate(zip(role_methods, (MUTED, BLUE, TEAL))):
        body.extend((dot(30 + 138 * index, 317, color), label(39 + 138 * index, 321, NAMES[method], size=11)))
    body.append(label(460, 321, "Labels show the number of contributing families.", size=11, color=MUTED))
    svg(results / "role_sensitivity.svg", 960, 340, body)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--results", type=Path, default=OUTPUT)
    args = parser.parse_args()
    plot(args.data, args.results)


if __name__ == "__main__":
    main()
