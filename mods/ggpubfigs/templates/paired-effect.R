#!/usr/bin/env Rscript
# Paired-effect analysis and publication figure using base R.
#
# Usage:
#   Rscript paired-effect.R input.csv outdir [FIRST SECOND]
#
# Input:
#   CSV with columns: id,before,after
#
# Optional arguments:
#   FIRST, SECOND replace "Before" and "After" on the figure. Labels wider
#   than 12 ASCII characters or containing non-ASCII characters are shown as
#   A and B, with their original names recorded in the statistics CSV.
#
# Environment:
#   FIGKIT_SVG=1 additionally writes outdir/paired-effect.svg.
#
# Outputs (never overwritten):
#   outdir/paired-effect.pdf
#   outdir/paired-effect.png
#   outdir/paired-effect-stats.csv
#   outdir/paired-effect.svg (when FIGKIT_SVG=1)

options(stringsAsFactors = FALSE)

MAX_UNMAPPED_LABEL_WIDTH <- 12L

fail <- function(...) {
  stop(sprintf(...), call. = FALSE)
}

usage <- function() {
  paste(
    "Usage: Rscript paired-effect.R input.csv outdir [FIRST SECOND]",
    "",
    "Input CSV columns: id,before,after",
    "The analysis is a two-sided paired t-test on after - before.",
    "FIRST and SECOND optionally replace the Before and After figure labels.",
    "Labels wider than 12 ASCII characters or containing non-ASCII characters",
    "are shown as A and B; original names are saved in the statistics CSV.",
    "Set FIGKIT_SVG=1 to also write paired-effect.svg.",
    sep = "\n"
  )
}

label_has_non_ascii <- function(label) {
  any(as.integer(charToRaw(label)) > 127L)
}

prepare_labels <- function(first_label, second_label) {
  first_label <- trimws(first_label)
  second_label <- trimws(second_label)
  if (!nzchar(first_label) || !nzchar(second_label)) {
    fail("FIRST and SECOND labels must not be empty.")
  }
  if (any(grepl("\r", c(first_label, second_label), fixed = TRUE)) ||
      any(grepl("\n", c(first_label, second_label), fixed = TRUE))) {
    fail("FIRST and SECOND labels must be single-line text.")
  }

  label_text <- c(first_label, second_label)
  non_ascii <- vapply(label_text, label_has_non_ascii, logical(1))
  mapped <- any(non_ascii)
  if (!mapped) {
    widths <- nchar(label_text, type = "width", allowNA = TRUE)
    mapped <- anyNA(widths) || any(widths > MAX_UNMAPPED_LABEL_WIDTH)
  }

  list(
    first = if (mapped) "A" else first_label,
    second = if (mapped) "B" else second_label,
    original_first = first_label,
    original_second = second_label,
    mapped = mapped
  )
}

read_pairs <- function(path) {
  if (!file.exists(path)) {
    fail("Input file does not exist: %s", path)
  }
  if (dir.exists(path)) {
    fail("Input path is a directory, not a CSV file: %s", path)
  }
  info <- file.info(path)
  if (is.na(info$size) || info$size <= 0) {
    fail("Input CSV is empty: %s", path)
  }

  raw <- readBin(path, what = "raw", n = info$size)
  if (length(raw) >= 3L &&
      identical(as.integer(raw[1:3]), c(239L, 187L, 191L))) {
    raw <- raw[-(1:3)]
  }
  if (!length(raw)) {
    fail("Input CSV is empty after removing the byte-order mark: %s", path)
  }
  if (any(raw == as.raw(0L))) {
    fail("Input CSV contains null bytes and is not valid text: %s", path)
  }

  text <- rawToChar(raw)
  Encoding(text) <- "UTF-8"
  data <- tryCatch(
    utils::read.csv(
      text = text,
      header = TRUE,
      colClasses = "character",
      check.names = FALSE,
      strip.white = TRUE,
      comment.char = "",
      quote = "\"",
      blank.lines.skip = TRUE,
      fill = FALSE,
      na.strings = "NA"
    ),
    error = function(err) {
      fail("Could not parse input CSV: %s", conditionMessage(err))
    }
  )

  if (!nrow(data)) {
    fail("Input CSV contains a header but no data rows.")
  }

  required <- c("id", "before", "after")
  for (column in required) {
    count <- sum(names(data) == column)
    if (count == 0L) {
      fail("Input CSV is missing required column '%s'.", column)
    }
    if (count > 1L) {
      fail("Input CSV has duplicate required column '%s'.", column)
    }
  }

  id <- trimws(data[[which(names(data) == "id")]])
  before_text <- data[[which(names(data) == "before")]]
  after_text <- data[[which(names(data) == "after")]]

  missing_id <- is.na(id) | !nzchar(id)
  if (any(missing_id)) {
    rows <- paste(utils::head(which(missing_id) + 1L, 8L), collapse = ", ")
    fail("Missing or empty id value(s) at CSV row(s): %s.", rows)
  }

  duplicated_id <- duplicated(id)
  if (any(duplicated_id)) {
    dup_values <- unique(id[duplicated_id])
    shown <- paste(utils::head(dup_values, 8L), collapse = ", ")
    fail("Duplicate id value(s): %s.", shown)
  }

  parse_finite <- function(values, column) {
    missing <- is.na(values) | !nzchar(trimws(values))
    parsed <- suppressWarnings(as.numeric(values))
    invalid <- missing | is.na(parsed) | !is.finite(parsed)
    if (any(invalid)) {
      rows <- paste(utils::head(which(invalid) + 1L, 8L), collapse = ", ")
      fail(
        "Column '%s' must contain only complete, finite numeric values (invalid CSV row(s): %s).",
        column, rows
      )
    }
    parsed
  }

  before <- parse_finite(before_text, "before")
  after <- parse_finite(after_text, "after")

  data.frame(
    id = id,
    before = before,
    after = after,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

analyse_pairs <- function(data) {
  n <- nrow(data)
  if (n < 2L) {
    fail("At least two complete pairs are required for a paired t-test.")
  }

  difference <- data$after - data$before
  if (any(!is.finite(difference))) {
    fail("Paired differences are not finite; check for numeric overflow.")
  }

  variance <- stats::var(difference)
  standard_deviation <- stats::sd(difference)
  if (!is.finite(variance) || variance <= 0 ||
      !is.finite(standard_deviation) || standard_deviation <= 0) {
    fail("Paired differences have zero or non-finite variance; the paired t-test is undefined.")
  }

  test <- tryCatch(
    stats::t.test(
      difference,
      mu = 0,
      alternative = "two.sided",
      conf.level = 0.95
    ),
    error = function(err) {
      fail("Paired t-test failed: %s", conditionMessage(err))
    }
  )

  ci <- as.numeric(test$conf.int)
  t_statistic <- as.numeric(test$statistic)
  degrees_freedom <- as.numeric(test$parameter)
  p_value <- as.numeric(test$p.value)
  mean_difference <- mean(difference)
  values <- c(
    mean(data$before), mean(data$after), mean_difference,
    standard_deviation, standard_deviation / sqrt(n),
    ci, t_statistic, degrees_freedom, p_value
  )
  if (length(values) != 10L || any(!is.finite(values)) ||
      ci[1] > mean_difference || mean_difference > ci[2]) {
    fail("Paired t-test returned invalid or non-finite statistics.")
  }

  summary <- data.frame(
    n = as.integer(n),
    mean_before = mean(data$before),
    mean_after = mean(data$after),
    mean_difference = mean_difference,
    sd_difference = standard_deviation,
    se_difference = standard_deviation / sqrt(n),
    ci_level = 0.95,
    ci_lower = ci[1],
    ci_upper = ci[2],
    t_statistic = t_statistic,
    df = degrees_freedom,
    p_value = p_value,
    alternative = "two.sided",
    difference_definition = "after - before",
    check.names = FALSE
  )

  list(data = data, difference = difference, summary = summary)
}

format_number <- function(x, digits = 3L) {
  trimws(formatC(x, format = "g", digits = digits))
}

format_p_value <- function(p) {
  if (p < 0.001) {
    "p < 0.001"
  } else {
    paste0("p = ", formatC(p, format = "f", digits = 3L))
  }
}

dodge_equal_x <- function(values, center, max_offset = 0.06) {
  x <- rep(center, length(values))
  groups <- split(seq_along(values), match(values, unique(values)))
  for (indices in groups) {
    if (length(indices) > 1L) {
      x[indices] <- center +
        seq(-max_offset, max_offset, length.out = length(indices))
    }
  }
  x
}

draw_paired_plot <- function(result) {
  data <- result$data
  summary <- result$summary
  labels <- result$labels
  first_label <- labels$first
  second_label <- labels$second
  difference_label <- paste(second_label, "-", first_label)
  n <- nrow(data)
  before_x <- dodge_equal_x(data$before, center = 1)
  after_x <- dodge_equal_x(data$after, center = 2)

  before_colour <- "#0072B2"
  after_colour <- "#D55E00"
  effect_colour <- "#009E73"
  line_colour <- grDevices::adjustcolor("#4B5563", alpha.f = 0.48)
  axis_colour <- "#374151"
  grid_colour <- "#E5E7EB"

  y_all <- c(data$before, data$after)
  y_range <- diff(range(y_all))
  if (!is.finite(y_range) || y_range <= 0) {
    fail("Cannot draw paired trajectories because the combined values have zero range.")
  }
  y_pad <- max(y_range * 0.08, .Machine$double.eps * max(1, abs(y_all)))
  y_limit <- range(y_all) + c(-y_pad, y_pad)

  effect_values <- c(0, summary$ci_lower, summary$ci_upper,
                     summary$mean_difference)
  effect_range <- diff(range(effect_values))
  if (!is.finite(effect_range) || effect_range <= 0) {
    fail("Cannot draw the mean difference because its interval has zero range.")
  }
  effect_pad <- max(effect_range * 0.14,
                    .Machine$double.eps * max(1, abs(effect_values)))
  effect_limit <- range(effect_values) + c(-effect_pad, effect_pad)

  graphics::layout(matrix(c(1L, 2L), nrow = 1L), widths = c(1.12, 1))
  graphics::par(
    oma = c(4.3, 0, 0.2, 0),
    mgp = c(2.2, 0.55, 0),
    tcl = -0.25,
    las = 1,
    bty = "l",
    cex = 0.82
  )

  graphics::par(mar = c(3.2, 4.35, 2.35, 1.0))
  graphics::plot(
    NA,
    xlim = c(0.72, 2.28),
    ylim = y_limit,
    axes = FALSE,
    xlab = "",
    ylab = "Measured value"
  )
  graphics::title(main = "A  Within-ID paired observations", adj = 0,
                  cex.main = 0.9, font.main = 2)
  graphics::axis(1, at = c(1, 2), labels = c(first_label, second_label),
                 col = axis_colour, col.axis = axis_colour, lwd = 0.8)
  graphics::axis(2, col = axis_colour, col.axis = axis_colour,
                 lwd = 0.8, cex.axis = 0.82)
  graphics::abline(h = pretty(y_limit), col = grid_colour, lwd = 0.45)

  graphics::segments(
    before_x, data$before,
    after_x, data$after,
    col = line_colour,
    lwd = 0.65
  )
  graphics::points(
    before_x, data$before,
    pch = 21, bg = before_colour, col = "#FFFFFF",
    cex = 0.88, lwd = 0.55
  )
  graphics::points(
    after_x, data$after,
    pch = 21, bg = after_colour, col = "#FFFFFF",
    cex = 0.88, lwd = 0.55
  )
  graphics::box(bty = "l", col = axis_colour, lwd = 0.8)

  graphics::par(mar = c(3.2, 4.45, 2.35, 1.2))
  graphics::plot(
    NA,
    xlim = c(0.58, 1.42),
    ylim = effect_limit,
    axes = FALSE,
    xlab = "",
    ylab = sprintf("Difference (%s)", difference_label)
  )
  graphics::title(main = "B  Mean paired difference", adj = 0,
                  cex.main = 0.9, font.main = 2)
  graphics::axis(1, at = 1, labels = difference_label,
                 col = axis_colour, col.axis = axis_colour, lwd = 0.8)
  graphics::axis(2, col = axis_colour, col.axis = axis_colour,
                 lwd = 0.8, cex.axis = 0.82)
  graphics::abline(h = pretty(effect_limit), col = grid_colour, lwd = 0.45)
  graphics::abline(h = 0, col = "#6B7280", lty = 2, lwd = 0.85)

  graphics::segments(
    1, summary$ci_lower,
    1, summary$ci_upper,
    col = effect_colour, lwd = 1.45
  )
  graphics::segments(
    c(0.92, 0.92), c(summary$ci_lower, summary$ci_upper),
    c(1.08, 1.08), c(summary$ci_lower, summary$ci_upper),
    col = effect_colour, lwd = 1.45
  )
  graphics::points(
    1, summary$mean_difference,
    pch = 23, bg = effect_colour, col = "#FFFFFF",
    cex = 1.55, lwd = 0.65
  )
  graphics::box(bty = "l", col = axis_colour, lwd = 0.8)

  df_label <- format_number(summary$df, 4L)
  t_label <- format_number(summary$t_statistic, 3L)
  mean_label <- format_number(summary$mean_difference, 4L)
  lower_label <- format_number(summary$ci_lower, 4L)
  upper_label <- format_number(summary$ci_upper, 4L)
  p_label <- format_p_value(summary$p_value)

  graphics::mtext(
    sprintf(
      "n = %d pairs; lines connect the same ID; difference = %s.",
      n, difference_label
    ),
    side = 1, outer = TRUE, line = 3.35, adj = 0.015,
    cex = 0.72, col = axis_colour
  )
  graphics::mtext(
    sprintf(
      "Mean difference = %s (95%% t CI %s to %s).",
      mean_label, lower_label, upper_label
    ),
    side = 1, outer = TRUE, line = 2.2, adj = 0.015,
    cex = 0.72, col = "#111827"
  )
  graphics::mtext(
    sprintf(
      "Paired t-test: t(%s) = %s, %s.",
      df_label, t_label, p_label
    ),
    side = 1, outer = TRUE, line = 1.15, adj = 0.015,
    cex = 0.72, col = "#111827"
  )
}

render_png <- function(path, result, width_mm, height_mm, dpi) {
  pixel_width <- round(width_mm / 25.4 * dpi)
  pixel_height <- round(height_mm / 25.4 * dpi)
  if (capabilities("cairo")) {
    grDevices::png(
      filename = path,
      width = pixel_width,
      height = pixel_height,
      units = "px",
      res = dpi,
      bg = "white",
      type = "cairo"
    )
  } else {
    grDevices::png(
      filename = path,
      width = pixel_width,
      height = pixel_height,
      units = "px",
      res = dpi,
      bg = "white"
    )
  }
  closed <- FALSE
  on.exit({
    if (!closed && grDevices::dev.cur() > 1L) {
      grDevices::dev.off()
    }
  }, add = TRUE)
  draw_paired_plot(result)
  grDevices::dev.off()
  closed <- TRUE
}

render_pdf <- function(path, result, width_mm, height_mm) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(
      filename = path,
      width = width_in,
      height = height_in,
      family = "sans",
      bg = "white"
    )
  } else {
    grDevices::pdf(
      file = path,
      width = width_in,
      height = height_in,
      family = "Helvetica",
      bg = "white",
      useDingbats = FALSE
    )
  }
  closed <- FALSE
  on.exit({
    if (!closed && grDevices::dev.cur() > 1L) {
      grDevices::dev.off()
    }
  }, add = TRUE)
  draw_paired_plot(result)
  grDevices::dev.off()
  closed <- TRUE
}

render_svg <- function(path, result, width_mm, height_mm) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  grDevices::svg(
    filename = path,
    width = width_in,
    height = height_in,
    onefile = FALSE,
    family = "sans",
    bg = "white"
  )
  closed <- FALSE
  on.exit({
    if (!closed && grDevices::dev.cur() > 1L) {
      grDevices::dev.off()
    }
  }, add = TRUE)
  draw_paired_plot(result)
  grDevices::dev.off()
  closed <- TRUE
}

assert_file_signature <- function(path, signature, label) {
  if (!file.exists(path) || is.na(file.info(path)$size) ||
      file.info(path)$size <= 0) {
    fail("%s output is missing or empty: %s", label, path)
  }
  con <- file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  actual <- readBin(con, what = "raw", n = length(signature))
  if (!identical(actual, signature)) {
    fail("%s output has an invalid file signature: %s", label, path)
  }
}

assert_svg_document <- function(path) {
  if (!file.exists(path) || is.na(file.info(path)$size) ||
      file.info(path)$size <= 0) {
    fail("SVG output is missing or empty: %s", path)
  }
  con <- file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  prefix <- rawToChar(readBin(
    con,
    what = "raw",
    n = as.integer(min(4096, file.info(path)$size))
  ))
  if (!grepl("<svg", prefix, fixed = TRUE)) {
    fail("SVG output does not contain an SVG document element: %s", path)
  }
}

commit_one_no_overwrite <- function(source, destination) {
  if (file.exists(destination) || dir.exists(destination)) {
    fail("Refusing to overwrite existing output: %s", destination)
  }

  linked <- isTRUE(file.link(source, destination))
  if (linked) {
    unlink(source)
    return(invisible(TRUE))
  }
  if (file.exists(destination) || dir.exists(destination)) {
    fail("Refusing to overwrite existing output: %s", destination)
  }

  copied <- isTRUE(file.copy(
    source, destination,
    overwrite = FALSE,
    copy.mode = TRUE,
    copy.date = TRUE
  ))
  if (!copied) {
    fail("Could not create output without overwriting: %s", destination)
  }
  unlink(source)
  invisible(TRUE)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 1L && args[[1]] %in% c("-h", "--help")) {
    cat(usage(), "\n", sep = "")
    return(invisible(NULL))
  }
  if (length(args) != 2L && length(args) != 4L) {
    fail("%s", usage())
  }

  input_path <- args[[1]]
  out_dir <- args[[2]]
  first_label <- if (length(args) == 4L) args[[3]] else "Before"
  second_label <- if (length(args) == 4L) args[[4]] else "After"
  if (!nzchar(trimws(input_path)) || !nzchar(trimws(out_dir))) {
    fail("Input path and output directory must not be empty.")
  }
  labels <- prepare_labels(first_label, second_label)
  want_svg <- identical(Sys.getenv("FIGKIT_SVG", unset = ""), "1")

  data <- read_pairs(input_path)
  result <- analyse_pairs(data)
  result$labels <- labels

  if (file.exists(out_dir) && !dir.exists(out_dir)) {
    fail("Output path exists and is not a directory: %s", out_dir)
  }
  if (!dir.exists(out_dir) &&
      !isTRUE(dir.create(out_dir, recursive = TRUE, showWarnings = FALSE))) {
    fail("Could not create output directory: %s", out_dir)
  }

  if (identical(Sys.getenv("FIGKIT_STATS_ONLY"), "1")) {
    dest <- file.path(out_dir, "paired-effect-stats.csv")
    if (file.exists(dest)) fail("Statistics file already exists")
    utils::write.csv(result$summary, dest, row.names = FALSE)
    return(invisible(NULL))
  }
  outputs <- c(pdf = "paired-effect.pdf", png = "paired-effect.png")
  if (want_svg) {
    outputs <- c(outputs, svg = "paired-effect.svg")
  }
  outputs <- c(outputs, csv = "paired-effect-stats.csv")
  targets <- file.path(out_dir, unname(outputs))
  names(targets) <- names(outputs)
  existing <- targets[file.exists(targets) | dir.exists(targets)]
  if (length(existing)) {
    fail(
      "Refusing to overwrite existing output(s): %s",
      paste(basename(unname(existing)), collapse = ", ")
    )
  }

  staging <- tempfile(pattern = ".paired-effect-", tmpdir = out_dir)
  if (!dir.create(staging, recursive = FALSE, showWarnings = FALSE)) {
    fail("Could not create a staging directory inside: %s", out_dir)
  }
  on.exit({
    if (dir.exists(staging)) {
      unlink(staging, recursive = TRUE, force = TRUE)
    }
  }, add = TRUE)

  staged <- file.path(staging, unname(outputs))
  names(staged) <- names(outputs)

  stats_table <- result$summary
  mapped_labels <- isTRUE(labels$mapped)
  if (mapped_labels) {
    stats_table$first_figure_label <- labels$first
    stats_table$second_figure_label <- labels$second
    stats_table$first_original_label <- labels$original_first
    stats_table$second_original_label <- labels$original_second
  }
  utils::write.csv(
    stats_table,
    file = staged[["csv"]],
    row.names = FALSE,
    quote = mapped_labels,
    na = ""
  )

  width_mm <- 183
  height_mm <- 104
  dpi <- 300
  render_png(staged[["png"]], result, width_mm, height_mm, dpi)
  render_pdf(staged[["pdf"]], result, width_mm, height_mm)
  if (want_svg) {
    render_svg(staged[["svg"]], result, width_mm, height_mm)
  }

  assert_file_signature(
    staged[["pdf"]],
    charToRaw("%PDF-"),
    "PDF"
  )
  assert_file_signature(
    staged[["png"]],
    as.raw(c(0x89, 0x50, 0x4E, 0x47, 0x0D, 0x0A, 0x1A, 0x0A)),
    "PNG"
  )
  if (want_svg) {
    assert_svg_document(staged[["svg"]])
  }
  if (!file.exists(staged[["csv"]]) ||
      is.na(file.info(staged[["csv"]])$size) ||
      file.info(staged[["csv"]])$size <= 0) {
    fail("Statistics CSV output is missing or empty.")
  }

  committed <- character()
  tryCatch(
    {
      for (key in names(outputs)) {
        commit_one_no_overwrite(staged[[key]], targets[[key]])
        committed <- c(committed, targets[[key]])
      }
    },
    error = function(err) {
      for (path in rev(committed)) {
        if (file.exists(path)) {
          unlink(path)
        }
      }
      fail("%s", conditionMessage(err))
    }
  )

  s <- result$summary
  cat(sprintf("Input: %s\n", input_path))
  cat(sprintf(
    "n = %d pairs; mean difference = %s (95%% t CI %s to %s)\n",
    s$n,
    format_number(s$mean_difference, 6L),
    format_number(s$ci_lower, 6L),
    format_number(s$ci_upper, 6L)
  ))
  cat(sprintf(
    "Paired t-test: t(%s) = %s, %s\n",
    format_number(s$df, 6L),
    format_number(s$t_statistic, 6L),
    format_p_value(s$p_value)
  ))
  cat("Outputs:\n")
  for (path in unname(targets)) {
    cat(sprintf(
      "  %s\n",
      normalizePath(path, winslash = "/", mustWork = FALSE)
    ))
  }
  invisible(NULL)
}

main()
