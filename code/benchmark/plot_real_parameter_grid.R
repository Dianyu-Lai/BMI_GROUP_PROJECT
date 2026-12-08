# Run from code/ after python -m parameter_retuning.inspect_real_grid.
args <- commandArgs(trailingOnly = TRUE)
directory <- if (length(args)) args[[1L]] else "benchmark/results/real_parameter_grid"
dataset_label <- if (length(args) > 1L) args[[2L]] else "CSA/HSSP validation alignments"
grid <- read.delim(file.path(directory, "grid.tsv"))
methods <- c("RVNE", "SCAW-RVNE")
parameters <- c("r", "s1", "s2")
colors <- c(RVNE = "#17639C", "SCAW-RVNE" = "#137963")
ink <- "#172D3C"
muted <- "#49606F"
guide <- "#DEE7ED"
default <- grid$r == .8 & grid$s1 == .8 & grid$s2 == .8
stopifnot(all(table(grid$method) == 1331L), sum(default) == length(methods))
stopifnot(length(unique(grid$n)) == 1L)

scatter <- function(metric) {
  title <- toupper(metric)
  values <- grid[[paste0("mean_", metric)]]
  best <- grid[[paste0("rank_", metric)]] == 1L
  limits <- extendrange(values, f = .06)
  ticks <- pretty(limits, n = 5L)
  ticks <- ticks[ticks >= limits[1L] & ticks <= limits[2L]]

  png(file.path(directory, paste0(tolower(metric), "_scatter.png")),
      width = 1980L, height = 1260L, res = 150L, bg = "white", type = "cairo")
  on.exit(dev.off())
  par(mfrow = c(2L, 3L), oma = c(3.4, 1.6, 5.1, 1.25), family = "sans",
      fg = ink, col.axis = muted, col.lab = ink, col.main = ink, mgp = c(1.75, .54, 0), tcl = -.22)
  set.seed(2072L)
  for (method in methods) {
    rows <- grid$method == method
    best_row <- which(rows & best)
    default_row <- which(rows & default)
    stopifnot(length(best_row) == 1L)
    for (parameter in parameters) {
      par(mar = c(3.0, 3.9, 3.0, .9))
      x <- grid[[parameter]]
      levels <- sort(unique(x))
      plot(NA_real_, xlim = c(-.055, 1.055), ylim = limits, xaxs = "i", yaxs = "i", axes = FALSE,
           xlab = "", ylab = if (parameter == "r") title else "")
      abline(h = ticks, v = levels, col = guide, lwd = .8)
      abline(h = values[default_row], col = "#74828B", lty = 2L, lwd = .9)
      axis(1L, at = levels, labels = format(levels, trim = TRUE), cex.axis = .72, col = guide)
      axis(2L, at = ticks, las = 1L, cex.axis = .76, col = guide)
      points(x[rows] + runif(sum(rows), -.028, .028), values[rows], pch = 16L, cex = .45,
             col = adjustcolor(colors[[method]], alpha.f = .22))
      points(x[default_row], values[default_row], pch = 22L, bg = "white", col = ink, cex = 1.2, lwd = 1.2)
      points(x[best_row], values[best_row], pch = 23L, bg = colors[[method]], col = "white", cex = 1.55, lwd = 1.2)
      title(main = paste(method, "  /  ", parameter), adj = 0, line = .65, cex.main = 1.02)
    }
  }
  mtext(paste(title, "across the real-data RVNE parameter grid"), side = 3L, outer = TRUE,
        adj = 0, line = 3.03, cex = 1.6, font = 2L, col = ink)
  mtext(sprintf("%d %s   |   1,331 settings per method   |   Mean across alignments", grid$n[1L], dataset_label),
        side = 3L, outer = TRUE, adj = 0, line = 1.53, cex = .86, col = muted)
  mtext("Diamond: best observed setting on this metric   |   Square / dashed line: published parameter triple (0.8, 0.8, 0.8)",
        side = 1L, outer = TRUE, adj = 0, line = 1.58, cex = .75, col = muted)
  mtext("Each point is a full parameter triple. Small horizontal offsets separate settings with the same parameter value.",
        side = 1L, outer = TRUE, adj = 0, line = .4, cex = .73, col = muted)
}

for (metric in c("auroc", "auprc")) scatter(metric)
