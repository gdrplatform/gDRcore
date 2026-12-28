# The identity check of the regression gate: the full tables of the base, compared with identical().
#
# The tolerances of helper-regression_gate.R are the margin between two systems, so they cannot show that a
# change leaves the fits as they were: a move in the sixth digit of ec50 passes them. This check stores the
# whole tables of the base (every column, fit_type and fit_id included), compares the tables of the code
# under test with identical(), column by column, and names the first column and row that differ.
#
# identical() holds only on the platform the reference was pinned on: the same R version, BLAS and LAPACK.
# On another platform the check prints a notice and skips, and the tolerances of the summaries apply. A
# change that must not move the outputs is checked once on the reference platform before it is merged.
#
# The reference (fixtures/regression_gate_identity.rds) is written only by fixtures/pin_regression_identity.R,
# under the rules of the fixture of the summaries: on the commit of main that is the new base, in a commit of
# its own. It is listed in .Rbuildignore: the check runs from a source checkout, so the tables stay out of the
# package tarball. Like the rest of the gate it runs only with GDR_REGRESSION_GATE=true.
#
# Mirrored in the other package: gDRutils and gDRcore carry the same file; change both together.

gate_identity_path <- function() testthat::test_path("fixtures", "regression_gate_identity.rds")

# what identical() depends on besides the code
gate_identity_platform <- function() {
  list(r_version = R.version.string, platform = R.version$platform,
       blas = basename(extSoftVersion()[["BLAS"]]), lapack = basename(La_library()))
}

# An assay in the layout of gate_assay_dt(), as the check stores it, without record_id: that id names one run
# (two runs of one commit differ in it), not a result. fit_id stays: it is compared like every column.
gate_identity_table <- function(se, assay) {
  dt <- gate_assay_dt(se, assay)
  if (is.null(dt)) {
    return(NULL)
  }
  data.table::setattr(dt, "keys", NULL)
  if ("record_id" %in% names(dt)) {
    data.table::set(dt, j = "record_id", value = NULL)
  }
  dt
}

.gate_identity_value <- function(x) {
  if (is.numeric(x) && length(x) == 1L) sprintf("%.17g", x) else paste(deparse(x), collapse = "")
}

# What differs between a stored table and the table of the code under test: character(0) when they are
# identical, otherwise one line that names the first column, and in it the first row, that differ.
gate_identity_diff <- function(expected, observed) {
  if (is.null(observed)) {
    return("the assay is missing")
  }
  if (!identical(names(expected), names(observed))) {
    return(sprintf("columns differ: stored [%s], now [%s]", toString(names(expected)), toString(names(observed))))
  }
  if (NROW(expected) != NROW(observed)) {
    return(sprintf("row count differs: stored %d, now %d", NROW(expected), NROW(observed)))
  }
  for (j in names(expected)) {
    e <- expected[[j]]
    o <- observed[[j]]
    if (identical(e, o)) {
      next
    }
    if (!identical(class(e), class(o))) {
      return(sprintf("column '%s': class differs (stored %s, now %s)", j, toString(class(e)), toString(class(o))))
    }
    row <- which(!mapply(identical, as.list(e), as.list(o), USE.NAMES = FALSE))[1]
    if (is.na(row)) {
      return(sprintf("column '%s': the values are identical but the attributes differ", j))
    }
    return(sprintf("column '%s', row %d: stored %s, now %s", j, row,
                   .gate_identity_value(e[[row]]), .gate_identity_value(o[[row]])))
  }
  character(0)
}

# The units that differ from the reference, by label, with what differs; an empty list when none does.
gate_identity_compare <- function(reference, units) {
  out <- list()
  for (label in union(names(reference$units), names(units))) {
    d <- if (is.null(reference$units[[label]])) {
      "the unit is not in the reference"
    } else {
      gate_identity_diff(reference$units[[label]], units[[label]])
    }
    if (length(d)) {
      out[[label]] <- d
    }
  }
  out
}

# Skips, and says why, when the reference was pinned on another platform.
skip_unless_identity_platform <- function(reference) {
  now <- gate_identity_platform()
  if (!identical(reference$platform, now)) {
    fmt <- function(p) toString(unlist(p))
    msg <- sprintf(paste("the identity check runs only on the platform of the reference (%s), not here (%s);",
                         "the tolerances of the summaries apply"), fmt(reference$platform), fmt(now))
    message(msg)
    testthat::skip(msg)
  }
}

# Writes the reference: `units` is a named list of gate_identity_table() results and `inputs` what the units
# depend on besides the code under test (gate_inputs() of the units file).
gate_identity_write <- function(units, inputs, path, note) {
  reference <- list(
    comment = paste("Regression-gate identity reference: the full tables of the base, compared with identical().",
                    "Re-pin only with fixtures/pin_regression_identity.R, on the commit of main that is the new",
                    "base, and only in a commit of its own that is reviewed."),
    note = note,
    pinned = format(Sys.time(), "%Y-%m-%d", tz = "UTC"),
    platform = gate_identity_platform(),
    inputs = inputs,
    units = units)
  saveRDS(reference, path, compress = "xz", version = 3)
  invisible(path)
}
