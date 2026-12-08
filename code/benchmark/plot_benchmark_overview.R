# Generate the two benchmark overview figures from the saved result tables.
# Run from code/: Rscript benchmark/plot_benchmark_overview.R

results <- "benchmark/results"
output <- file.path(results, "overview")
dir.create(output, showWarnings = FALSE, recursive = TRUE)

read_result <- function(...) {
  read.delim(file.path(results, ...), check.names = FALSE, na.strings = c("", "nan"))
}

synthetic <- read_result("scaw_expansion_v1", "summary.tsv")
paired <- read_result("scaw_expansion_v1", "paired_summary.tsv")
families <- read_result("scaw_expansion_v1", "families.tsv")
real_summary <- read_result("real_world_v1", "verified_followup", "method_summary.tsv")
real_families <- read_result("real_world_v1", "verified_followup", "metrics_by_family.tsv")
pilot <- read_result("real_world_v1", "pilot_pf01177", "pilot_metrics_by_method.tsv")

ink <- "#132638"
muted <- "#4F6472"
grid <- "#DFE7EB"
blue <- "#116B91"
orange <- "#A65726"
green <- "#267B66"
grey <- "#697581"

new_figure <- function(name) {
  png(file.path(output, name), width = 1880, height = 1410, res = 150, bg = "white", type = "cairo")
  par(mfrow = c(2, 2), oma = c(3.0, 1.4, 5.4, 1.3), family = "sans",
      fg = ink, col.axis = muted, col.lab = ink, col.main = ink, mgp = c(1.8, 0.52, 0), tcl = -0.22)
}

finish_figure <- function(heading, subtitle, footnote) {
  mtext(heading, side = 3, outer = TRUE, line = 2.9, adj = 0, cex = 1.8, font = 2, col = ink)
  mtext(subtitle, side = 3, outer = TRUE, line = 1.55, adj = 0, cex = 0.87, col = muted)
  mtext(footnote, side = 1, outer = TRUE, line = 1.1, adj = 0, cex = 0.74, col = muted)
  invisible(dev.off())
}

panel <- function(title, xlim, ylim, margins, xlabel = "", ylabel = "") {
  par(mar = margins)
  plot(NA, xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "i", axes = FALSE, xlab = xlabel, ylab = ylabel)
  title(main = title, adj = 0, line = 0.9, cex.main = 1.05)
}

horizontal_axes <- function(x, y, labels) {
  abline(v = x, col = grid, lwd = 0.8)
  axis(1, at = x, labels = format(x, trim = TRUE), cex.axis = 0.77, col = grid)
  axis(2, at = y, labels = labels, las = 1, tick = FALSE, cex.axis = 0.78)
}

synthetic_methods <- c("paper", "retuned", "A", "B", "C", "D")
synthetic_labels <- c("Published RVNE", "Retuned RVNE", "A  Uniform window", "B  Segment-bounded",
                      "C  Center weighting", "D  Full SCAW-RVNE")
synthetic_metrics <- c(auprc = "AUPRC", spearman = "Spearman")
metric_colors <- c(auprc = blue, spearman = orange)
metric_markers <- c(auprc = 16, spearman = 17)

new_figure("benchmark1_synthetic.png")

main <- subset(synthetic, suite == "main" & condition == "all")
ticks <- seq(0.7, 1, 0.05)
y <- 6:1
panel("A  Main suite", c(0.70, 1.015), c(0.0, 6.6), c(3.4, 10.0, 2.4, 1.1), "Score")
horizontal_axes(ticks, y, synthetic_labels)
for (metric in names(synthetic_metrics)) {
  rows <- main[main$metric == metric, ]
  rows <- rows[match(synthetic_methods, rows$method), ]
  stopifnot(all(rows$n_valid == 12L))
  points(rows$mean, y, pch = metric_markers[metric], col = metric_colors[metric], cex = 1.18)
}
legend("bottomleft", legend = unname(synthetic_metrics), pch = metric_markers, col = metric_colors,
       horiz = TRUE, bty = "n", cex = 0.8, inset = c(0.02, -0.01))

contrasts <- c("D-retuned", "B-A", "C-A", "D-A")
contrast_labels <- c("D vs retuned RVNE", "B vs A", "C vs A", "D vs A")
ticks <- seq(-0.04, 0.12, 0.04)
y <- 4:1
panel("B  Paired main-suite differences", range(ticks), c(0.45, 4.55), c(3.4, 9.7, 2.4, 1.1), "Score difference")
horizontal_axes(ticks, y, contrast_labels)
abline(v = 0, col = grey, lwd = 1.1, lty = 2)
for (i in seq_along(synthetic_metrics)) {
  metric <- names(synthetic_metrics)[i]
  rows <- paired[paired$suite == "main" & paired$condition == "all" & paired$metric == metric, ]
  rows <- rows[match(contrasts, rows$contrast), ]
  stopifnot(all(rows$n_valid == 12L))
  yy <- y + if (i == 1L) 0.12 else -0.12
  segments(rows$ci_low, yy, rows$ci_high, yy, col = metric_colors[metric], lwd = 2.2)
  points(rows$mean_delta, yy, pch = metric_markers[metric], col = metric_colors[metric], cex = 1.04)
}

display_methods <- c("paper", "retuned", "A", "D")
display_colors <- c(paper = grey, retuned = green, A = orange, D = blue)
display_markers <- c(paper = 1, retuned = 15, A = 17, D = 16)

draw_conditions <- function(suite, metric, conditions, x) {
  values <- synthetic[synthetic$suite == suite & synthetic$metric == metric, ]
  for (method in display_methods) {
    rows <- values[values$method == method, ]
    rows <- rows[match(conditions, rows$condition), ]
    stopifnot(all(rows$n_valid == 12L))
    lines(x, rows$mean, type = "b", col = display_colors[method], pch = display_markers[method], lwd = 1.75)
  }
}

panel("C  Localization of short motifs", c(2.6, 8.4), c(0, 1), c(4, 5, 2.4, 1.4),
      "Conserved motif length (residues)", "Motif IoU")
abline(h = seq(0, 1, 0.2), col = grid)
axis(1, at = c(3, 5, 8), col = grid, cex.axis = 0.8)
axis(2, at = seq(0, 1, 0.2), las = 1, col = grid, cex.axis = 0.8)
draw_conditions("motif", "motif_iou", c("3", "5", "8"), c(3, 5, 8))
legend("topleft", legend = synthetic_labels[match(display_methods, synthetic_methods)],
       col = display_colors, pch = display_markers, lty = 1, bty = "n", cex = 0.72)

indels <- subset(families, suite == "indel" & method == "D")
conditions <- c("low", "medium", "high")
observed_gap <- 100 * sapply(conditions, function(condition) mean(indels$actual_gap[indels$condition == condition]))
panel("D  Ranking under insertions and deletions", c(0, 27), c(0.58, 1), c(4, 5, 2.4, 1.4),
      "Observed mean MSA gaps (%)", "AUPRC")
abline(h = seq(0.6, 1, 0.1), col = grid)
axis(1, at = observed_gap, labels = sprintf("%.1f", observed_gap), col = grid, cex.axis = 0.8)
axis(2, at = seq(0.6, 1, 0.1), las = 1, col = grid, cex.axis = 0.8)
draw_conditions("indel", "auprc", conditions, observed_gap)
finish_figure("Benchmark 1 | Simulated alignments",
              "12 held-out families per condition, two replicates per family, frozen RVNE parameters",
              "Panels A, C and D show family macro means. Panel B shows paired family differences with 95% bootstrap intervals.")

primary <- subset(real_summary, gap_threshold == 0.3)
ap <- subset(primary, metric == "auprc_vs_unannotated")
method_names <- c(rvne_published = "Published RVNE", rvne_retuned = "Retuned RVNE", scaw_rvne = "SCAW-RVNE",
                  shannon = "Shannon", kl = "KL divergence", jsd = "Jensen–Shannon",
                  al2co_variance = "AL2CO variance", blosum62_cost = "BLOSUM62 cost", blosum62_sop = "BLOSUM62 SOP",
                  adjusted_entropy = "Adjusted entropy", clustalw_consensus = "ClustalW consensus")
method_order <- ap$method[order(ap$family_macro_mean, decreasing = TRUE)]
stopifnot(setequal(method_order, names(method_names)), all(primary$n_families == 4L),
          all(primary$n_reference_protein_blocks == 3L))

primary_family <- subset(real_families, gap_threshold == 0.3 & method == "scaw_rvne")
prevalence <- mean(primary_family$positive_prevalence)
total_columns <- primary_family$positive_columns + primary_family$background_columns
random_recall <- mean(ceiling(0.1 * total_columns) / total_columns)

new_figure("benchmark2_real.png")

real_panel <- function(name, metric, limits, ticks, baseline) {
  records <- primary[primary$metric == metric, ]
  records <- records[match(method_order, records$method), ]
  y <- rev(seq_len(nrow(records)))
  panel(name, limits, c(0.5, length(y) + 0.55), c(3.4, 9.8, 2.5, 1.25), "Score")
  horizontal_axes(ticks, y, unname(method_names[method_order]))
  abline(v = baseline, col = grey, lty = 2, lwd = 1.15)
  colors <- ifelse(records$method == "scaw_rvne", blue, grey)
  markers <- ifelse(records$method == "scaw_rvne", 18, 16)
  segments(records$ci_low, y, records$ci_high, y, col = colors, lwd = 1.65)
  points(records$family_macro_mean, y, pch = markers, col = colors, cex = 1.13)
}

real_panel("A  AUPRC vs unannotated background", "auprc_vs_unannotated", c(0, 0.85),
           seq(0, 0.8, 0.2), prevalence)
real_panel("B  AUROC vs unannotated background", "auroc_vs_unannotated", c(0.3, 1.02),
           seq(0.4, 1, 0.2), 0.5)
real_panel("C  Recall in the top 10% of eligible columns", "recall_at_10pct", c(0, 1.02),
           seq(0, 1, 0.2), random_recall)

family_order <- c("PF00394", "PF00450", "PF02525", "PF07732", "PF01177")
family_labels <- c(family_order[1:4], "PF01177 (seed)")
y <- 5:1
panel("D  AUPRC by family", c(0, 0.83), c(0, 5.55), c(3.4, 8.7, 2.5, 1.25), "AUPRC")
horizontal_axes(seq(0, 0.8, 0.2), y, family_labels)
abline(h = 1.5, col = grid, lty = 2)
comparison <- c("rvne_published", "rvne_retuned", "scaw_rvne")
comparison_colors <- c(grey, green, blue)
comparison_markers <- c(1, 15, 18)
for (i in seq_along(comparison)) {
  method <- comparison[i]
  records <- real_families[real_families$gap_threshold == 0.3 & real_families$method == method, ]
  seed <- pilot[pilot$gap_threshold == 0.3 & pilot$method == method, ]
  values <- setNames(c(records$auprc_vs_unannotated, seed$auprc_vs_unannotated), c(records$family_id, seed$pfam))
  stopifnot(all(is.finite(values[family_order])))
  points(values[family_order], y + (i - 2) * 0.17, col = comparison_colors[i], pch = comparison_markers[i], cex = 1.17)
}
legend("bottomleft", legend = unname(method_names[comparison]), col = comparison_colors, pch = comparison_markers,
       horiz = TRUE, bty = "n", cex = 0.69, inset = c(0.01, 0))
finish_figure("Benchmark 2 | Curated catalytic residues",
              "30% column gap cutoff | Four full-alignment Pfam families across three reference proteins",
              "A–C show family macro means and 95% protein-block intervals. Dashed lines mark prevalence or random-rank references. D includes the seed pilot.")
