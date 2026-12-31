# The identity check of the regression gate (see helper-regression_gate_identity.R): the assays of the units of
# the gate that hold fits or are made from them (.GATE_FIT_ASSAYS), in full, against the reference pinned on the
# base, with identical(). The helpers are mirrored from gDRutils and tested there; this file tests the data of
# gDRcore. Opt-in like the rest of the gate.

test_that("the identity check leaves out the run-specific record_id and keeps fit_id", {
  dt <- data.table::data.table(Gnumber = "G1", x = 1, fit_id = "abc", record_id = "run-1")
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(Metrics = BumpyMatrix::splitAsBumpyMatrix(dt, row = 1, column = 1)))
  columns <- names(gate_identity_table(se, "Metrics"))
  expect_false("record_id" %in% columns)
  expect_true(all(c("Gnumber", "fit_id", "x") %in% columns))
})

.read_identity_reference <- function() {
  require_gate_package("gDRtestData")
  path <- gate_identity_path()
  if (!file.exists(path)) {
    stop("the regression gate is on but the identity reference is missing (", path, "); it is not part of the ",
         "package tarball, so run the gate from a source checkout", call. = FALSE)
  }
  reference <- readRDS(path)
  changed <- gate_changed(gate_inputs(), reference$inputs)
  if (length(changed)) {
    gate_stop_unpinned(changed, paste("gDRtestData", gate_inputs()$gDRtestData),
                       paste("gDRtestData", reference$inputs$gDRtestData))
  }
  reference
}

test_that("the fits of the units of the gate are identical to the reference", {
  reference <- .read_identity_reference()
  skip_unless_identity_platform(reference)
  diffs <- gate_identity_compare(reference, gate_identity_units(gate_objects_cached()))
  expect(length(diffs) == 0L, paste(c("units that are not identical to the reference:",
                                      sprintf("  %s: %s", names(diffs), unlist(diffs))), collapse = "\n"))
})

test_that("the identity check catches a move of 1e-12 in one ec50", {
  reference <- .read_identity_reference()
  skip_unless_identity_platform(reference)
  units <- gate_identity_units(gate_objects_cached())
  label <- "regen::generateNoiseRawData::single-agent::Metrics"
  expect_true(label %in% names(units))
  row <- which(is.finite(units[[label]]$ec50) & units[[label]]$ec50 != 0)[1]
  data.table::set(units[[label]], i = row, j = "ec50", value = units[[label]]$ec50[row] * (1 + 1e-12))
  diffs <- gate_identity_compare(reference, units)
  expect_identical(names(diffs), label)
  expect_match(diffs[[label]], sprintf("^column 'ec50', row %d:", row))
})

test_that("the identity check catches a move of 1e-12 in one combination score", {
  reference <- .read_identity_reference()
  skip_unless_identity_platform(reference)
  units <- gate_identity_units(gate_objects_cached())
  label <- "regen::generateComboMatrixSmall::combination::scores"
  expect_true(label %in% names(units))
  dt <- units[[label]]
  col <- grep("score", names(dt)[vapply(dt, is.numeric, logical(1))], value = TRUE, ignore.case = TRUE)[1]
  row <- which(is.finite(dt[[col]]) & dt[[col]] != 0)[1]
  data.table::set(dt, i = row, j = col, value = dt[[col]][row] * (1 + 1e-12))
  units[[label]] <- dt
  diffs <- gate_identity_compare(reference, units)
  expect_identical(names(diffs), label)
  expect_match(diffs[[label]], sprintf("^column '%s', row %d:", col, row))
})
