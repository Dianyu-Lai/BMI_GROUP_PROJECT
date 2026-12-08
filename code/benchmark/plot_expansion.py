"""Draw the benchmark figures from saved family-level tables."""

import argparse
from collections import defaultdict
from math import isfinite
from pathlib import Path

import numpy as np

from .plot_rvne import BLUE, COPPER, GRID, INK, MUTED, TEAL, label, line, svg
from .run_expansion import DEFAULT_OUTPUT, RATE_AUROCS
from .run_supplemental_benchmark import read_tsv


MAIN = ("paper", "retuned", "D")
AB = ("A", "B", "C", "D")
TARGET_METHODS = ("paper", "retuned", "A", "D")
NAMES = dict(paper="Paper RVNE", retuned="Retuned RVNE", A="Uniform (A)", B="B", C="C", D="SCAW (D)")
COLORS = dict(paper=MUTED, retuned=BLUE, A="#824f91", B=BLUE, C=COPPER, D=TEAL)
ABLATION_LABELS = dict(A="A Uniform", B="B Segment", C="C Center", D="D Both")


def dot(x, y, color, radius=3, opacity=1.):
    return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" fill="{color}" fill-opacity="{opacity}"/>'


def panel(body, index, title, xlabels, ylabel, bounds, *, xbounds=None, xlabel="", tick_digits=2):
    left, top, width, height = 75 + 480 * (index % 2), 115 + 270 * (index // 2), 360, 150
    low, high = bounds
    start, stop = xbounds or (-.25, max(1, len(xlabels) - 1) + .25)
    x = lambda value: left + width * (value - start) / (stop - start)
    y = lambda value: top + height * (high - value) / (high - low)
    body.append(label(left, top - 29, title, size=16, bold=True))
    body.append(label(left, top - 11, ylabel, size=11, color=MUTED))
    for tick in np.linspace(low, high, 5):
        body.extend((line(left, y(tick), left + width, y(tick)),
                     label(left - 8, y(tick) + 4, f"{tick:.{tick_digits}f}", size=11, anchor="end")))
    ticks = np.linspace(start, stop, len(xlabels)) if xbounds else range(len(xlabels))
    for position, name in zip(ticks, xlabels):
        body.append(label(x(position), top + height + 19, name, size=11, anchor="middle"))
    if xlabel:
        body.append(label(left + width / 2, top + height + 38, xlabel, size=12, anchor="middle"))
    return x, y


def heading(title, subtitle, methods=()):
    body = [label(30, 33, title, size=23, bold=True), label(30, 56, subtitle, color=MUTED)]
    for i, method in enumerate(methods):
        x = 520 + 104 * i
        body.extend((dot(x, 52, COLORS[method]), label(x + 8, 56, NAMES[method], size=11)))
    return body


def profiles(folder, rows, methods, name, title):
    body = heading(title, "Each line connects scores from the same test family.")
    grouped = defaultdict(dict)
    for row in rows:
        grouped[row["family_id"]][row["method"]] = row
    captions = [ABLATION_LABELS.get(method, NAMES[method]) if "A" in methods else NAMES[method]
                for method in methods]
    for i, (metric, caption, bounds) in enumerate((("auprc", "AUPRC", (0, 1)),
                                                   ("spearman", "Spearman correlation", (-1, 1)))):
        x, y = panel(body, i, caption, captions, caption, bounds)
        for group in grouped.values():
            points = [(x(j), y(value), method) for j, method in enumerate(methods)
                      if method in group and isfinite(value := float(group[method][metric]))]
            body.extend(line(a, b, c, d, GRID) for (a, b, _), (c, d, _) in zip(points, points[1:]))
            body.extend(dot(a, b, COLORS[method], opacity=.45) for a, b, method in points)
        for j, method in enumerate(methods):
            values = [float(group[method][metric]) for group in grouped.values() if method in group]
            finite = [value for value in values if isfinite(value)]
            if finite:
                body.append(dot(x(j), y(np.mean(finite)), COLORS[method], radius=6))
    svg(folder / name, 960, 320, body)


def deltas(folder, rows, summary):
    contrasts = ("retuned-paper", "D-retuned", "D-paper", "B-A", "C-A", "D-B", "D-C", "interaction")
    captions = ("Tune", "Context", "Both", "B−A", "C−A", "D−B", "D−C", "Interact.")
    body = heading("Paired differences on the main suite", "Dots are families. Bars show 95% bootstrap intervals around the mean.")
    for i, (metric, caption) in enumerate((("auprc", "AUPRC"), ("spearman", "Spearman"))):
        by_contrast = {name: [float(row["delta"]) for row in rows if row["metric"] == metric and
                             row["contrast"] == name and isfinite(float(row["delta"]))] for name in contrasts}
        bound = max(.01, max((abs(value) for vals in by_contrast.values() for value in vals), default=0.) * 1.08)
        x, y = panel(body, i, f"Change in {caption}", captions, "Paired difference", (-bound, bound), tick_digits=3)
        body.append(line(x(-.25), y(0), x(len(contrasts) - .75), y(0), MUTED))
        for j, contrast in enumerate(contrasts):
            for k, value in enumerate(by_contrast[contrast]):
                body.append(dot(x(j + ((k % 5) - 2) * .035), y(value), BLUE, radius=2.5, opacity=.55))
            stat = summary[contrast, metric]
            low, high, mean = (float(stat[key]) for key in ("ci_low", "ci_high", "mean_delta"))
            if isfinite(low):
                body.append(line(x(j), y(low), x(j), y(high), INK, 2))
            if isfinite(mean):
                body.append(dot(x(j), y(mean), INK, radius=4))
            body.append(label(x(j), 303, f"{stat['wins']}/{stat['ties']}/{stat['losses']}", size=10, anchor="middle"))
    body.append(label(30, 323, "Wins / ties / losses", size=11, color=MUTED))
    svg(folder / "paired_differences.svg", 960, 340, body)


def mean_lines(body, index, table, keys, labels, metric, title, xlabel, bounds=(0, 1)):
    x, y = panel(body, index, title, labels, title, bounds, xlabel=xlabel)
    for method in TARGET_METHODS:
        lookup = {(row["condition"], row["metric"]): float(row["mean"])
                  for row in table if row["method"] == method}
        points = [(x(i), y(value)) for i, key in enumerate(keys)
                  if isfinite(value := lookup.get(key if metric is None else (key, metric), np.nan))]
        body.extend(line(a, b, c, d, COLORS[method], 2) for (a, b), (c, d) in zip(points, points[1:]))
        body.extend(dot(a, b, COLORS[method]) for a, b in points)


def plot(folder):
    families = read_tsv(folder / "families.tsv")
    summary = read_tsv(folder / "summary.tsv")
    suites = {row["suite"] for row in families}
    if "main" in suites:
        main = [row for row in families if row["suite"] == "main"]
        profiles(folder, main, MAIN, "three_methods.svg", "RVNE parameter and context comparison")
        profiles(folder, main, ("retuned", *AB), "factorial_ablation.svg", "SCAW factorial ablation")
        pairs = [row for row in read_tsv(folder / "paired_families.tsv") if row["suite"] == "main"]
        stats = {(row["contrast"], row["metric"]): row for row in read_tsv(folder / "paired_summary.tsv")
                 if row["suite"] == "main"}
        deltas(folder, pairs, stats)
    if "motif" in suites:
        table = [row for row in summary if row["suite"] == "motif"]
        conditions = sorted({row["condition"] for row in table}, key=int)
        body = heading("Detection of short conserved motifs", "Points are test-family means.", TARGET_METHODS)
        for i, (metric, title) in enumerate((("auprc", "AUPRC"), ("motif_iou", "Motif IoU"))):
            mean_lines(body, i, table, conditions, conditions, metric, title, "Motif length (residues)")
        svg(folder / "short_motifs.svg", 960, 330, body)
    if "indel" in suites:
        body = heading("Conservation scoring under indels", "Each dot is one family at one indel setting.", TARGET_METHODS)
        data = [row for row in families if row["suite"] == "indel" and row["method"] in TARGET_METHODS]
        high = max(.05, np.ceil(max(float(row["actual_gap"]) for row in data) * 20) / 20)
        ticks = [f"{x:.1f}%" for x in np.linspace(0, high * 100, 5)]
        for i, (metric, name) in enumerate((("auprc", "AUPRC"), ("spearman", "Spearman"),
                                            ("sensitivity", "Sensitivity"), ("specificity", "Specificity"))):
            x, y = panel(body, i, name, ticks, name, (-1 if metric == "spearman" else 0, 1),
                         xbounds=(0, high), xlabel="Observed gap proportion (%)")
            for row in data:
                if isfinite(value := float(row[metric])):
                    body.append(dot(x(float(row["actual_gap"])), y(value), COLORS[row["method"]], opacity=.55))
        svg(folder / "indel_robustness.svg", 960, 600, body)
    if "mutation" in suites:
        body = heading("Discrimination between mutation rates", "Higher −RVNE indicates a faster rate in the AUROC panel.", TARGET_METHODS)
        table = [row for row in summary if row["suite"] == "mutation" and row["condition"] == "all"]
        mean_lines(body, 0, table, [("all", metric) for metric in RATE_AUROCS],
                   ("Low–medium", "Medium–high", "Low–high"), None, "Pairwise AUROC", "Mutation-rate contrast")
        finite_scores = [float(row["mean"]) for row in table if row["metric"].startswith("mean_score_") and
                         isfinite(float(row["mean"])) and row["method"] in TARGET_METHODS]
        score_max = max(1., np.ceil(max(finite_scores, default=0.) * 4) / 4)
        mean_lines(body, 1, table, [("all", f"mean_score_{rate}") for rate in ("low", "medium", "high")],
                   ("Low (0.06)", "Medium (0.32)", "High (1.00)"), None, "Mean conservation score",
                   "Relative mutation rate", bounds=(0, score_max))
        svg(folder / "mutation_rates.svg", 960, 330, body)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=DEFAULT_OUTPUT)
    plot(parser.parse_args().results)


if __name__ == "__main__":
    main()
