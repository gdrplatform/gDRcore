#!/usr/bin/env Rscript
# Re-pins the regression-gate fixture of gDRcore (fixtures/regression_gate_pipeline.json).
#
# DO NOT RUN THIS IN A PULL REQUEST THAT CHANGES CODE. The fixture is the base; it is re-written only
# on the commit of main that becomes the new base, and only in a commit of its own, which a reviewer
# reads (the diff of the fixture is the list of what moved). Before pinning, run
#   Rscript tests/testthat/fixtures/pin_regression_gate.R --check
# on the same commit: it computes the units twice and stops unless the two agree exactly, as the
# selfcheck of the digest script of the CI pipeline does.
#
# Usage, from the root of the package, with gDRcore, gDRutils and gDRtestData installed (R CMD INSTALL
# --library=<private>):
#   Rscript tests/testthat/fixtures/pin_regression_gate.R [--check] [--out=<file>] [--commit=<sha>]
# (--commit names the commit that is pinned when the sources are not a git checkout, as on a cluster
# that holds an export of the commit)
#
# The tolerance written into the fixture is set in gate_write_fixture() of helper-regression_gate.R.

args <- commandArgs(trailingOnly = TRUE)
out <- sub("^--out=", "", grep("^--out=", args, value = TRUE))
if (!length(out)) out <- "tests/testthat/fixtures/regression_gate_pipeline.json"
options(gDRcore.annotation_package = "gDRtestData")
suppressPackageStartupMessages({
  library(gDRcore)
  library(testthat)
})
for (f in c("helper-regression_gate.R", "helper-regression_gate_units.R")) {
  source(file.path("tests", "testthat", f), local = FALSE)
}

commit <- sub("^--commit=", "", grep("^--commit=", args, value = TRUE))
if (!length(commit)) {
  commit <- tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
                     error = function(e) "unknown")
  if (length(system2("git", c("status", "--porcelain", "--untracked-files=no"), stdout = TRUE))) {
    warning("the working tree has uncommitted changes: pin only on a clean commit of main")
  }
}
units <- gate_units()
if ("--check" %in% args) {
  again <- gate_units()
  stopifnot(identical(units, again))
  cat(sprintf("selfcheck: %d units, two runs identical\n", length(units)))
}
gate_write_fixture(units, gate_inputs(), out,
                   note = sprintf("gDRcore %s at commit %s, gDRutils %s, gDRtestData %s",
                                  utils::packageVersion("gDRcore"), commit[[1]], utils::packageVersion("gDRutils"),
                                  utils::packageVersion("gDRtestData")),
                   unreproducible = gate_unreproducible(),
                   unreproducible_note = gate_unreproducible_note)
cat(sprintf("pinned %d units to %s\n", length(units), out))
