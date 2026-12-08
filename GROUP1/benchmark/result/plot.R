# Draw comparable method bars from a saved, long-format results table.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: Rscript benchmark/result/plot.R INPUT.tsv|ARCHIVE.zip::MEMBER OUTPUT.png VALUE_COLUMN [FACETS] [COLUMN=VALUE,... ...]")
}
input <- args[[1L]]
output <- args[[2L]]
value_column <- args[[3L]]
facets <- if (length(args) >= 4L) strsplit(args[[4L]], ",", fixed = TRUE)[[1L]] else "metric"
location <- strsplit(input, "::", fixed = TRUE)[[1L]]
table <- if (length(location) == 2L) unz(location[[1L]], location[[2L]]) else input
rows <- read.delim(table, check.names = FALSE, na.strings = c("", "NA", "NaN", "nan"))

filters <- if (length(args) > 4L) strsplit(args[5L:length(args)], "=", fixed = TRUE) else list()
if (any(lengths(filters) != 2L) || !length(facets) || length(facets) > 2L) {
  stop("Use one or two facet columns and write filters as COLUMN=VALUE,...")
}
required <- c("method", value_column, facets, vapply(filters, function(parts) parts[[1L]], ""))
if (!all(required %in% names(rows))) {
  stop("Missing columns: ", paste(setdiff(required, names(rows)), collapse = ", "))
}
for (parts in filters) {
  rows <- rows[rows[[parts[[1L]]]] %in% strsplit(parts[[2L]], ",", fixed = TRUE)[[1L]], , drop = FALSE]
}
if (!nrow(rows) || !is.numeric(rows[[value_column]])) {
  stop("Select rows with a numeric value column.")
}
if (anyDuplicated(rows[c(facets, "method")])) {
  stop("Select one value per panel and method. Filter repeated groups or add a facet column.")
}

levels <- lapply(rows[facets], unique)
if (length(facets) == 1L) {
  panels <- rows[!duplicated(rows[facets]), facets, drop = FALSE]
  columns <- min(3L, nrow(panels))
  height <- ceiling(nrow(panels) / columns)
} else {
  panels <- expand.grid(rev(levels), stringsAsFactors = FALSE)[facets]
  columns <- length(levels[[2L]])
  height <- length(levels[[1L]])
}

methods <- unique(rows$method)
cap <- function(text) gsub("_", " ", text, fixed = TRUE)
margins <- max(5, 1 + max(nchar(cap(methods))) * .48)
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
png(output, width = 850 * columns, height = max(560, 210 + 34 * length(methods)) * height,
    res = 125, bg = "white")
par(mfrow = c(height, columns), mar = c(3.4, margins, 3.5, 1.5), family = "sans",
    col.axis = "#344456", col.main = "#172A3A")
for (i in seq_len(nrow(panels))) {
  panel <- rows
  for (name in facets) {
    panel <- panel[panel[[name]] %in% panels[[name]][i], , drop = FALSE]
  }
  panel <- panel[is.finite(panel[[value_column]]), , drop = FALSE]
  caption <- paste(vapply(panels[i, , drop = FALSE], as.character, ""), collapse = " | ")
  if (nrow(panel)) {
    order <- order(match(panel$method, methods), decreasing = TRUE)
    values <- panel[[value_column]][order]
    labels <- panel$method[order]
    colors <- ifelse(grepl("scaw", labels, ignore.case = TRUE) | labels == "D", "#177A72", "#708CA8")
    scale <- if ("metric" %in% facets) rows[[value_column]][rows$metric %in% panels$metric[i]] else rows[[value_column]]
    limits <- range(c(0, scale[is.finite(scale)]))
    padding <- max(diff(limits) * .06, 1e-8)
    barplot(values, names.arg = cap(labels), horiz = TRUE, las = 1,
            col = colors, border = NA, cex.names = .86, main = cap(caption),
            xlim = c(limits[[1L]] - padding, limits[[2L]] + padding))
  } else {
    plot.new()
    title(main = cap(caption))
    text(.5, .5, "No reported value", col = "#526476")
  }
}
invisible(dev.off())
