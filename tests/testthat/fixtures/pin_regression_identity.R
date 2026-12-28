#!/usr/bin/env Rscript
# Re-pins the identity reference of the regression gate of gDRcore (fixtures/regression_gate_identity.rds).
#
# DO NOT RUN THIS IN A PULL REQUEST THAT CHANGES CODE. The reference is the base; it is re-written only on
# the commit of main that becomes the new base, only in a commit of its own, and on the platform that the
# identity check is meant to run on (the platform is stored in the reference). It regenerates the units
# twice (a few minutes each) and stops unless the two runs are identical.
#
# Usage, from the root of the package, with gDRcore, gDRutils and gDRtestData installed (R CMD INSTALL
# --library=<private>):
#   Rscript tests/testthat/fixtures/pin_regression_identity.R [--out=<file>] [--commit=<sha>]

args <- commandArgs(trailingOnly = TRUE)
out <- sub("^--out=", "", grep("^--out=", args, value = TRUE))
if (!length(out)) out <- "tests/testthat/fixtures/regression_gate_identity.rds"
options(gDRcore.annotation_package = "gDRtestData")
suppressPackageStartupMessages({
  library(gDRcore)
  library(testthat)
})
for (f in c("helper-regression_gate.R", "helper-regression_gate_units.R", "helper-regression_gate_identity.R")) {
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
units <- gate_identity_units()
stopifnot(identical(units, gate_identity_units()))
gate_identity_write(units, gate_inputs(), out,
                    note = sprintf("gDRcore %s at commit %s, gDRutils %s, gDRtestData %s",
                                   utils::packageVersion("gDRcore"), commit[[1]], utils::packageVersion("gDRutils"),
                                   utils::packageVersion("gDRtestData")))
cat(sprintf("pinned %d units to %s, two runs identical\n", length(units), out))
