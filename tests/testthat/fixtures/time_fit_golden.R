#!/usr/bin/env Rscript
# Times the fit of the golden single-agent object: the median of five runs of fit_SE() on the single-agent
# experiment of finalMAE_small of gDRtestData, written with the description of the machine to
# fixtures/regression_gate_timing.json. The stored value is the baseline that a change of the fitting code
# is compared with, on a comparable machine; the time is not part of the gate.
#
# Usage, from the root of the package, with gDRcore, gDRutils and gDRtestData installed:
#   Rscript tests/testthat/fixtures/time_fit_golden.R [--runs=<n>] [--out=<file>] [--commit=<sha>]

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default) {
  v <- sub(sprintf("^--%s=", name), "", grep(sprintf("^--%s=", name), args, value = TRUE))
  if (length(v)) v else default
}
runs <- as.integer(arg("runs", "5"))
out <- arg("out", "tests/testthat/fixtures/regression_gate_timing.json")
commit <- arg("commit", tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
                                 error = function(e) "unknown"))
suppressPackageStartupMessages(library(gDRcore))

se <- qs2::qs_read(system.file("testdata", "finalMAE_small.qs2", package = "gDRtestData"))[["single-agent"]]
invisible(suppressWarnings(suppressMessages(fit_SE(se))))  # warm-up: loading and the first allocations
seconds <- vapply(seq_len(runs), function(i) {
  unname(system.time(suppressWarnings(suppressMessages(fit_SE(se))))[["elapsed"]])
}, numeric(1))

cpu <- tryCatch(sub("^model name\\s*:\\s*", "", grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1]),
                error = function(e) NA_character_)
if (is.na(cpu)) {
  cpu <- tryCatch(system2("sysctl", c("-n", "machdep.cpu.brand_string"), stdout = TRUE), error = function(e) NA)
}
timing <- list(
  comment = paste("Time of fit_SE() on the single-agent experiment of finalMAE_small: median of the runs, in",
                  "seconds, after one warm-up run. Written by fixtures/time_fit_golden.R; not part of the gate."),
  measured = format(Sys.time(), "%Y-%m-%d", tz = "UTC"),
  commit = commit[[1]],
  packages = list(gDRcore = as.character(utils::packageVersion("gDRcore")),
                  gDRutils = as.character(utils::packageVersion("gDRutils")),
                  gDRtestData = as.character(utils::packageVersion("gDRtestData"))),
  median_seconds = stats::median(seconds),
  runs_seconds = seconds,
  machine = list(cpu = cpu, cores = parallel::detectCores(), os = utils::sessionInfo()$running,
                 r_version = R.version.string, blas = basename(extSoftVersion()[["BLAS"]])))
writeLines(jsonlite::toJSON(timing, auto_unbox = TRUE, pretty = TRUE, digits = NA), out)
cat(sprintf("median of %d runs: %.3f s, written to %s\n", runs, stats::median(seconds), out))
