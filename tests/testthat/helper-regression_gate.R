# The regression gate of the pipeline outputs: what a branch must not move, checked offline. It is OPT-IN.
#
# Switching it on. A default test run skips every test of the gate (they start with skip_unless_gate()).
# Set GDR_REGRESSION_GATE=true to run them, for example
#   GDR_REGRESSION_GATE=true NOT_CRAN=true Rscript -e 'testthat::test_local(".")'
# (testthat::test_local() and devtools::test() assume NOT_CRAN=true; under R CMD check set it as well).
# The gate skips on CRAN and on the Bioconductor build machines whatever the variable says. It is meant for
# a change that must not move the outputs (a fit, a normalization, a dependency), not for every commit: the
# fixture pins a base, and a normal merge may move it on purpose. Once on, the gate is loud: a fixture that
# was pinned on other inputs than the installed ones (the golden objects, the synthetic cell lines and
# drugs, the reference fit) FAILS and says what changed and how to re-pin (gate_stop_unpinned()); it never
# skips quietly.
#
# What is compared. A unit is one assay of one experiment of one dataset (the units are defined in
# helper-regression_gate_units.R, which differs between gDRutils and gDRcore). The fixture
# (fixtures/regression_gate_*.json) holds, for every unit, a summary of the assay table of the BASE it was
# pinned on: its shape, a digest of the keys and of the text columns, and for each numeric column the counts
# of NA and infinite values and weighted sums. A test computes the same summary for the code under test and
# compares: shape, keys and text exactly, numbers within a tolerance. A digest of the numbers would fail on
# the last digits that two systems may disagree on (fits), which is why the numbers are summed instead.
#
# The tolerance has three classes, written into the fixture. The assays that a pipeline computes without a
# fit (Normalized, Averaged, RawTreated, Controls, LogFoldChange) and every unit that only converts a stored
# object are arithmetic on numbers: 1e-8 relative to the size of the column, and 1e-10 per value where the
# column is zero. The fits are not portable to the last digit: single-agent fits within 1e-3, the combination
# fits and what is made from them (excess, isobolograms, scores, the MuSyC fit) within 1e-2, and a share of
# 1 % of the rows for the counts of NA and infinite values and of the fit types. These figures are the margin
# between systems, not a measurement of this fixture: two runs of one commit on one system are identical in
# every unit. A deterministic relative perturbation of 1e-12 and 1e-10 of the normalized readouts moves no
# unit beyond its tolerance except a few columns of the fits of two noise-free combination datasets and of
# what is made from them, which the fixture lists as unreproducible and does not compare.
#
# The fixture is the base. It is re-written ONLY by fixtures/pin_regression_gate.R, ONLY on the commit of
# main that is the new base, and ONLY in a commit of its own that a human reviews, never in a pull request
# that changes code: a change that moves the outputs on purpose lands first, the next run with the gate on
# names the units that moved, and the commit after it re-pins.
#
# What is not compared, and what a new assay does. The ids in .GATE_OPAQUE_COLS (fit_id, record_id) are part
# of the shape of a unit, so a unit that gains or loses one of these columns fails ("columns differ"), but
# their values are not compared: fit_id is a hash of the code and the settings of a fit function and moves
# with any edit of that code. A new assay of an object is not a unit, so it moves no summary and fails
# nothing; a new column of an assay that is a unit fails until the fixture is re-pinned. The digest script
# that the CI pipeline runs outside the packages differs on both points: it compares fit_id like any text
# column, so an edit of a fit function fails it even when no number moves, and it digests every assay of
# the time-course plate, so a new assay there is "present on one side only". The identity check
# (helper-regression_gate_identity.R) compares fit_id with identical() like every other column.
#
# Mirrored in the other package: gDRutils and gDRcore carry the same file,
# tests/testthat/helper-regression_gate.R; change both together.

# TRUE when the opt-in gate is switched on
gate_enabled <- function() identical(tolower(Sys.getenv("GDR_REGRESSION_GATE")), "true")

# the first line of every test of the gate
skip_unless_gate <- function() {
  if (!gate_enabled()) {
    testthat::skip("the regression gate is opt-in: set GDR_REGRESSION_GATE=true to run it")
  }
  testthat::skip_on_cran()
  testthat::skip_on_bioc()
}

# with the gate on, a missing package is a failure, not a skip
require_gate_package <- function(pkg = "gDRtestData") {
  skip_unless_gate()
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("the regression gate is on but ", pkg, " is not installed, so there is nothing to compare", call. = FALSE)
  }
}

# The names, among the inputs that a fixture was pinned on, that are not what is installed now.
gate_changed <- function(now, pinned) {
  sort(c(setdiff(names(now), names(pinned)), setdiff(names(pinned), names(now)),
         Filter(function(nm) !identical(now[[nm]], pinned[[nm]]), intersect(names(now), names(pinned)))))
}

# A fixture pinned on other inputs than the installed ones says nothing about the code under test. With the
# gate on that is a failure, with the reason and the remedy.
gate_stop_unpinned <- function(changed, installed, pinned) {
  stop(sprintf(paste("the regression gate was pinned on other inputs than the installed ones: %s changed",
                     "(installed %s, pinned on %s). Re-pin the fixture in its own commit with",
                     "tests/testthat/fixtures/pin_regression_gate.R, on the commit of main that is the new base"),
               toString(changed), installed, pinned), call. = FALSE)
}

# columns that identify a row (besides the text columns): concentration-like numbers
.GATE_KEY_REGEX <- "^(Concentration(_[0-9]+)?|Duration|Time|Day|Replicate)$"
# text columns that a fit writes and that two systems may assign differently to a few rows: they are
# summarized as counts per value, and not part of the digest of the text
.GATE_FIT_TEXT_COLS <- c("fit_type", "fit_message")
# columns that name where a row came from, not what it holds: the id of the recipe of a fit (a hash of
# the code and the settings of the fit function, which moves with any edit of that code) and the id of
# a record (run specific). They stay in the shape of a unit but are not compared.
.GATE_OPAQUE_COLS <- c("fit_id", "record_id")
# the fields of the summary of a numeric column, in the order the fixture stores them
.GATE_NUMERIC_FIELDS <- c("n_na", "n_pos_inf", "n_neg_inf", "sum", "abs_sum", "wsum", "abs_wsum")

# An assay as a data.table in a fixed layout: factors as text, columns by name (in the C locale: the
# collation of the session decides the order of sort(), and R CMD check runs the tests in the C locale),
# rows sorted by the keys and then by the numbers, so that two runs list the rows in the same order. The text a fit
# writes and the opaque ids are not keys: a label that two systems assign differently must not move
# the row.
gate_assay_dt <- function(se, assay) {
  if (!assay %in% SummarizedExperiment::assayNames(se)) {
    return(NULL)
  }
  dt <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, assay))
  for (j in names(dt)[vapply(dt, is.factor, logical(1))]) {
    data.table::set(dt, j = j, value = as.character(dt[[j]]))
  }
  data.table::setcolorder(dt, sort(names(dt), method = "radix"))
  is_num <- vapply(dt, is.numeric, logical(1))
  skipped <- c(.GATE_FIT_TEXT_COLS, .GATE_OPAQUE_COLS)
  keys <- names(dt)[(!is_num | grepl(.GATE_KEY_REGEX, names(dt))) & !names(dt) %in% skipped]
  list_cols <- names(dt)[vapply(dt, is.list, logical(1))]
  ord <- setdiff(c(keys, names(dt)[is_num]), list_cols)
  data.table::setorderv(dt, unique(ord), na.last = TRUE)
  attr(dt, "keys") <- setdiff(keys, list_cols)
  dt
}

# The digest of a table of columns: the text of every cell, hashed. The numbers are written with
# ten significant digits, so that the last bits of a concentration computed as 3^k do not matter.
gate_fingerprint <- function(df) {
  if (!NCOL(df)) {
    return("")
  }
  cell <- function(x) {
    if (is.list(x)) {
      vapply(x, function(e) paste(as.character(e), collapse = ","), character(1))
    } else if (is.numeric(x)) {
      ifelse(is.na(x), "NA", sprintf("%.10g", x))
    } else {
      ifelse(is.na(x), "NA", as.character(x))
    }
  }
  txt <- do.call(paste, c(unname(lapply(as.list(df), cell)), sep = "\t"))
  f <- tempfile()
  on.exit(unlink(f))
  writeBin(charToRaw(paste(c(paste(names(df), collapse = "\t"), txt), collapse = "\n")), f)
  unname(tools::md5sum(f))
}

# The summary of one assay table (the output of gate_assay_dt()).
gate_summarize_unit <- function(dt) {
  cols <- as.list(dt)
  is_num <- vapply(cols, is.numeric, logical(1))
  numeric <- lapply(cols[is_num], function(x) {
    i <- seq_along(x)
    fin <- is.finite(x)
    signif(c(sum(is.na(x)), sum(x == Inf, na.rm = TRUE), sum(x == -Inf, na.rm = TRUE),
             sum(x[fin]), sum(abs(x[fin])), sum(x[fin] * i[fin]), sum(abs(x[fin]) * i[fin])), 12)
  })
  fit_text <- intersect(.GATE_FIT_TEXT_COLS, names(dt)[!is_num])
  text <- names(dt)[!is_num & !names(dt) %in% c(fit_text, .GATE_OPAQUE_COLS)]
  # values and counts side by side: a value can be the empty string, which a JSON key cannot be
  counts <- lapply(cols[fit_text], function(x) {
    tab <- table(ifelse(is.na(x), "NA", as.character(x)))
    list(values = names(tab), counts = as.integer(tab))
  })
  list(nrow = NROW(dt), columns = names(dt),
       key_digest = gate_fingerprint(dt[, attr(dt, "keys"), with = FALSE]),
       text_digest = gate_fingerprint(dt[, text, with = FALSE]),
       text_counts = counts,
       numeric = numeric)
}

# The tolerance of a unit, from its label ("<family>::...::<assay>"). A unit that only converts a
# stored object runs no fit; so do the assays a pipeline computes without one. The others carry what a
# solver returned, and the combination fits are the least portable.
gate_tolerance <- function(fixture, label) {
  parts <- strsplit(label, "::", fixed = TRUE)[[1]]
  assay <- parts[length(parts)]
  fit <- assay %in% unlist(fixture$tolerance$fit_assays) && !identical(parts[[1]], "stored")
  kind <- if (!fit) "arithmetic" else if ("combination" %in% parts) "fit_combination" else "fit"
  tol <- fixture$tolerance[[kind]]
  list(kind = kind, rtol = tol$rtol, atol = tol$atol, share = tol$share,
       ignore = as.character(unlist(fixture$tolerance$unreproducible[[label]])))
}

# What differs between the pinned summary of a unit and the summary of the code under test: a
# character vector, empty when the unit is unchanged within the tolerance.
gate_compare_unit <- function(expected, observed, tol) {
  if (is.null(observed)) {
    return("the assay is missing")
  }
  if (!identical(as.character(unlist(expected$columns)), observed$columns)) {
    return(sprintf("columns differ: pinned [%s], now [%s]", toString(unlist(expected$columns)),
                   toString(observed$columns)))
  }
  n <- as.integer(expected$nrow)
  if (!identical(n, as.integer(observed$nrow))) {
    return(sprintf("row count differs: pinned %d, now %d", n, as.integer(observed$nrow)))
  }
  # a share of the rows that two systems may treat differently (fit types, NA and infinite values)
  allowed <- tol$share * n
  msg <- character(0)
  if (!identical(expected$key_digest, observed$key_digest)) msg <- c(msg, "key values differ")
  if (!identical(expected$text_digest, observed$text_digest)) msg <- c(msg, "text columns differ")
  for (col in names(observed$text_counts)) {
    e <- stats::setNames(as.integer(unlist(expected$text_counts[[col]]$counts)),
                         as.character(unlist(expected$text_counts[[col]]$values)))
    o <- stats::setNames(observed$text_counts[[col]]$counts, observed$text_counts[[col]]$values)
    levels <- union(names(e), names(o))
    count <- function(x) {
      v <- stats::setNames(integer(length(levels)), levels)
      v[names(x)] <- x
      v
    }
    # a row that changed its value leaves one level and enters another: half the distance
    moved <- sum(abs(count(e) - count(o))) / 2
    if (moved > allowed) {
      msg <- c(msg, sprintf("column '%s': %g of %d rows changed value (allowed %g)", col, moved, n, allowed))
    }
  }
  for (col in setdiff(names(observed$numeric), tol$ignore)) {
    e <- as.numeric(unlist(expected$numeric[[col]]))
    o <- observed$numeric[[col]]
    if (any(abs(e[1:3] - o[1:3]) > allowed)) {
      msg <- c(msg, sprintf("column '%s': the count of NA or infinite values differs (pinned %s, now %s)", col,
                            toString(e[1:3]), toString(o[1:3])))
    }
    # sums and position-weighted sums, against the size of the column (the sum of absolute values) and
    # an absolute margin per value (atol times the number of values, or the sum of the weights 1..n)
    for (pair in list(c(4, 5), c(6, 7))) {
      d <- abs(e[pair[1]] - o[pair[1]])
      scale <- max(e[pair[2]], o[pair[2]])
      margin <- tol$atol * (if (pair[1] == 4) n else n * (n + 1) / 2)
      if (is.na(d) || d > margin + tol$rtol * scale) {
        what <- if (pair[1] == 4) "sum" else "position-weighted sum"
        msg <- c(msg, sprintf(
          "column '%s' differs (%s: pinned %.12g, now %.12g, relative to the column %.3g; rtol %g, atol %g)",
          col, what, e[pair[1]], o[pair[1]], d / max(scale, .Machine$double.xmin), tol$rtol, tol$atol))
      }
    }
  }
  msg
}

gate_read_fixture <- function(path) {
  jsonlite::read_json(path, simplifyVector = FALSE)
}

# Writes the fixture: `summaries` is a named list of gate_summarize_unit() results and `inputs`
# what the units depend on besides the code under test (see gate_inputs() of the units file).
# `unreproducible` names, by label of a unit, the numeric columns that are not compared.
gate_write_fixture <- function(summaries, inputs, path, note, unreproducible = list(), unreproducible_note = "") {
  fixture <- list(
    comment = paste("Regression-gate fixture: the summary of the assay tables of the base that it was pinned on.",
                    "Re-pin only with fixtures/pin_regression_gate.R, on the commit of main that is the new base, and",
                    "only in a commit of its own that is reviewed; never in a pull request that changes code."),
    note = note,
    pinned = format(Sys.time(), "%Y-%m-%d", tz = "UTC"),
    r_version = R.version.string,
    numeric_fields = .GATE_NUMERIC_FIELDS,
    tolerance = list(
      # the assays that carry a fit or are made from one (the excess and scores of a combination, its
      # isobolograms and the MuSyC fit)
      fit_assays = c("Metrics", "GrowthRates", "excess", "isobolograms", "all_iso_points", "scores",
                     "musyc_params", "musyc_summary"),
      arithmetic = list(rtol = 1e-8, atol = 1e-10, share = 0),
      fit = list(rtol = 1e-3, atol = 1e-8, share = 0.01),
      fit_combination = list(rtol = 1e-2, atol = 1e-8, share = 0.01),
      # numbers that the fits of one unit do not reproduce, so that they are not compared (the other
      # columns of the unit are): the units of a pinned list only, with the reason in the note
      unreproducible = unreproducible,
      unreproducible_note = unreproducible_note),
    inputs = inputs,
    n_units = length(summaries),
    units = summaries)
  writeLines(jsonlite::toJSON(fixture, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"), path)
  invisible(path)
}
