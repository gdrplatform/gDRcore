####
# The fit of time-course data through the standard steps: the curves of every normalization type and
# window, the upper asymptote of the combination arms, and the pipeline. The reference plate is
# computed by hand (helper-time_course.R).
####

tc_name <- gDRutils::get_supported_experiments("time-course")

.tc_metrics <- .tc_metrics_of

# the fit of one row, cell line, type and window of the Averaged assay, with the given x_0
.tc_direct_fit <- function(se, row_filter, type, window, x_0 = 1) {
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Averaged"))
  slice <- av[eval(row_filter) & normalization_type == type & period == window & Concentration > 0,
              c("Concentration", "x", "x_std", "normalization_type"), with = FALSE]
  data.table::as.data.table(as.list(gDRutils::fit_drug_response_metrics(slice, x_0 = x_0)))
}

.tc_fit_cols <- c("xc50", "ec50", "h", "x_inf", "x_0", "r2", "N_conc", "x_AOC", "x_max", "x_mean")

test_that("fit_SE fits one curve for every row, normalization type and window", {
  fe <- .tc_fitted()
  expect_identical(SummarizedExperiment::assayNames(fe),
                   c("RawTreated", "Controls", "LogFoldChange", "Normalized", "Averaged", "Metrics"))
  m <- .tc_metrics(fe)
  expect_true(all(c("normalization_type", "period", "fit_source", "xc50", "x_0", "fit_type") %in% names(m)))
  expect_false("Duration" %in% names(m))
  expect_setequal(m$normalization_type, c("RV", "GR"))
  expect_setequal(m$period, c("early", "late"))
  expect_setequal(m$fit_source, "gDR")

  # 3 rows with a series of concentrations x 2 types x 2 windows; the vehicle has no curve to fit
  expect_identical(NROW(m), 12L)
  expect_identical(NROW(m[DrugName == "vehicle"]), 0L)
  expect_identical(NROW(m[, .N, by = c("DrugName", "DrugName_2", "normalization_type", "period")]), 12L)

  # every row is the fit of its own slice of the Averaged assay, x_0 = 1 for the single agents
  single <- m[DrugName_2 == "vehicle"]
  expect_identical(NROW(single), 8L)
  expect_true(all(single$x_0 == 1))
  for (i in seq_len(NROW(single))) {
    s <- single[i]
    direct <- .tc_direct_fit(fe, bquote(DrugName == .(s$DrugName) & DrugName_2 == "vehicle"),
                             s$normalization_type, s$period)
    expect_equal(unlist(s[, .tc_fit_cols, with = FALSE]), unlist(direct[, .tc_fit_cols, with = FALSE]))
  }

  # The windows are not pooled. GR(c) = 2^(1 - E(c)) - 1 reaches 0.5 where E = 1 - log2(1.5) = 0.415, that is
  # at c = potency * E / (1 - E) = 0.0710 for DrugA and 0.7095 for DrugB, in both windows.
  gr <- m[normalization_type == "GR" & DrugName_2 == "vehicle"]
  e50 <- 1 - log2(1.5)
  expect_equal(gr[DrugName == "DrugA", xc50], rep(0.1 * e50 / (1 - e50), 2), tolerance = 0.01)
  expect_equal(gr[DrugName == "DrugB", xc50], rep(e50 / (1 - e50), 2), tolerance = 0.01)
  # The RV of the window [0, 48) of DrugA stays above 0.5 at the highest concentration (the mean over the
  # frames 0 to 36 h of 2^(-0.99 t / 24) is 0.64), so it has no xc50; the RV of [48, 96) reaches 0.5 where
  # the mean of 2^(-E 48 / 24), 2^(-E 60 / 24) and 2^(-E 72 / 24) is 0.5.
  rv <- m[normalization_type == "RV" & DrugName == "DrugA" & DrugName_2 == "vehicle"]
  expect_true(is.infinite(rv[period == "early", xc50]))
  late <- stats::uniroot(function(conc) {
    e <- conc / (conc + 0.1)
    mean(2 ^ (-e * c(48, 60, 72) / 24)) - 0.5
  }, c(1e-3, 10))$root
  expect_equal(rv[period == "late", xc50], late, tolerance = 0.05)
})

test_that("fit_SE fits the types of curve_type only", {
  m <- .tc_metrics(.tc_fitted(curve_type = "RV"))
  expect_setequal(m$normalization_type, "RV")
  expect_identical(NROW(m), 6L)
})

test_that("the arms take the response of the partner alone as upper asymptote, by cell line, type and window", {
  # Two cell lines: DrugB is half as potent in CL1 (potency 1, E = 0.5 at 1) as in CL2 (potency 0.25, E = 0.8).
  # The arm DrugA + DrugB at 1 has the curve of DrugA starting where DrugB alone is, at 1:
  #   CL1: RV 0.7857 in [0, 48), 0.4247 in [48, 96) (the numbers of DrugA at 0.1), GR 0.4142 in both
  #   CL2: E = 0.8, RV(t) = 2^(-t / 30): (1 + 0.7579 + 0.5743 + 0.4353) / 4 = 0.6919 and
  #        (0.3299 + 0.25 + 0.1895) / 3 = 0.2564, and the GR is 2^(1 - 0.8) - 1, that is 0.1487
  input <- .tc_input(cell_lines = c("CL1", "CL2"))
  fe <- .tc_fitted(input)
  m <- .tc_metrics(fe)
  x_0 <- function(cl, type, window) {
    arm <- m[CellLineName == cl & DrugName == "DrugA" & DrugName_2 == "DrugB" &
               normalization_type == type & period == window, x_0]
    expect_identical(length(arm), 1L)
    arm
  }
  expect_equal(x_0("CL1", "RV", "early"), 0.7857)
  expect_equal(x_0("CL1", "RV", "late"), 0.4247)
  expect_equal(x_0("CL1", "GR", "early"), 0.4142)
  expect_equal(x_0("CL1", "GR", "late"), 0.4142)
  expect_equal(x_0("CL2", "RV", "early"), 0.6919)
  expect_equal(x_0("CL2", "RV", "late"), 0.2564)
  expect_equal(x_0("CL2", "GR", "early"), 0.1487)
  expect_equal(x_0("CL2", "GR", "late"), 0.1487)

  # the single agents keep x_0 = 1, the arms are the fits of their slices with that x_0
  expect_true(all(m[DrugName_2 == "vehicle", x_0] == 1))
  expect_identical(NROW(m[DrugName_2 == "DrugB"]), 8L)
  expect_true(all(m[DrugName_2 == "DrugB", fit_type] == "DRC3pHillFitModelFixS0"))
  for (cl in c("CL1", "CL2")) {
    for (type in c("RV", "GR")) {
      for (window in c("early", "late")) {
        direct <- .tc_direct_fit(
          fe, bquote(DrugName == "DrugA" & DrugName_2 == "DrugB" & CellLineName == .(cl)),
          type, window, x_0 = x_0(cl, type, window)
        )
        arm <- m[CellLineName == cl & DrugName == "DrugA" & DrugName_2 == "DrugB" &
                   normalization_type == type & period == window]
        expect_equal(unlist(arm[, .tc_fit_cols, with = FALSE]), unlist(direct[, .tc_fit_cols, with = FALSE]))
      }
    }
  }
  # the Averaged values of the partner alone are the x_0 of the arm, which the fit does not move
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(fe, "Averaged"))
  alone <- av[DrugName == "DrugB" & Concentration == 1 & DrugName_2 == "vehicle" &
                normalization_type == "RV" & period == "early", stats::setNames(x, CellLineName)]
  expect_equal(alone[["CL1"]], x_0("CL1", "RV", "early"))
  expect_equal(alone[["CL2"]], x_0("CL2", "RV", "early"))
})

test_that("an arm without the partner alone at its concentration has its upper asymptote fitted, with a warning", {
  input <- .tc_input()
  input <- input[!(Gnumber == "DrugB" & Gnumber_2 == "vehicle")]
  res <- .tc_warnings(.tc_fitted(input))
  expect_match(res$warnings, "no response of the partner alone at its concentration for the arm(s)",
               fixed = TRUE, all = FALSE)
  expect_match(res$warnings, "DrugA_DrugA_unknown_DrugB_DrugB_unknown_1", fixed = TRUE, all = FALSE)
  m <- .tc_metrics(res$value)
  # the single agent keeps x_0 = 1 and the arm is not fitted with the 3-parameter model that fixes it at 1
  expect_true(all(m[DrugName == "DrugA" & DrugName_2 == "vehicle", x_0] == 1))
  arm <- m[DrugName == "DrugA" & DrugName_2 == "DrugB"]
  expect_identical(NROW(arm), 4L)
  expect_false(any(arm$fit_type == "DRC3pHillFitModelFixS0"))
})

test_that("a partner alone stored in the second slot is the reference of the arm, not an arm", {
  # DrugB alone as the vehicle with DrugB at c in the second slot: one row for each concentration
  input <- .tc_input()
  b_alone <- input[Gnumber == "DrugB" & Gnumber_2 == "vehicle"]
  b_alone[, `:=`(Gnumber_2 = Gnumber, DrugName_2 = DrugName, Concentration_2 = Concentration,
                 Gnumber = "vehicle", DrugName = "vehicle", Concentration = 0)]
  input <- rbind(input[!(Gnumber == "DrugB" & Gnumber_2 == "vehicle")], b_alone)

  tc <- gDRutils::get_supported_experiments("time-course")
  se <- average_SE(normalize_SE(.tc_se(input), data_type = tc, periods = .tc_periods), data_type = tc)
  arms <- .time_course_arms(se)
  expect_identical(NROW(arms), 1L)
  rd <- SummarizedExperiment::rowData(se)
  expect_identical(rd[arms$row, "DrugName"], "DrugA")
  expect_identical(rd[arms$ref_row, "DrugName"], "vehicle")
  expect_identical(rd[arms$ref_row, "Concentration_2"], 1)
  expect_identical(arms$ref_conc, 1)

  res <- .tc_warnings(.tc_quiet(fit_SE(se, data_type = tc)))
  expect_false(any(grepl("no response of the partner alone", res$warnings)))
  m <- .tc_metrics(res$value)
  # the rows with the vehicle in the first slot have no curve, so no Metrics
  expect_identical(NROW(m[DrugName == "vehicle"]), 0L)
  # the arm has the x_0 of the partner alone at 1, as with DrugB alone in the first slot
  arm <- m[DrugName == "DrugA" & DrugName_2 == "DrugB"]
  expect_identical(NROW(arm), 4L)
  expect_true(all(arm$fit_type == "DRC3pHillFitModelFixS0"))
  ref <- .tc_metrics(.tc_fitted())[DrugName == "DrugA" & DrugName_2 == "DrugB"]
  data.table::setkey(arm, normalization_type, period)
  data.table::setkey(ref, normalization_type, period)
  expect_equal(arm$x_0, ref$x_0)
  expect_equal(arm$xc50, ref$xc50)
})

test_that("a fit function that cannot fix x_0 leaves the arms at the standard fit", {
  # no x_0 and no ... among its arguments
  fit_fn <- function(avg_dt, cap = 0.1) gDRutils::fit_drug_response_metrics(avg_dt, cap = cap)
  m <- .tc_metrics(.tc_fitted(fit_fn = fit_fn))
  expect_identical(NROW(m), 12L)
  # (a flat response, as the GR of an arm can be, is reported as a flat curve at its mean)
  hill <- m[fit_type == "DRC3pHillFitModelFixS0"]
  expect_gt(NROW(hill[DrugName_2 == "DrugB"]), 0L)
  expect_true(all(hill$x_0 == 1))
  # x_0 given by the caller is the caller's, in the arms as well
  m2 <- .tc_metrics(.tc_fitted(fit_args = list(x_0 = 0.9)))
  hill2 <- m2[fit_type == "DRC3pHillFitModelFixS0"]
  expect_gt(NROW(hill2[DrugName_2 == "DrugB"]), 0L)
  expect_true(all(hill2$x_0 == 0.9))
})

test_that("the time-course fit is one recipe in the provenance that can be run again", {
  fe <- .tc_fitted(pcutoff = 0.1)
  recipe <- gDRutils::get_fit_provenance(fe, "Metrics", "gDR")
  expect_identical(recipe$called_by, "se_function")
  expect_identical(recipe$fn$name, ".fit_time_course")
  expect_identical(recipe$fn$package, "gDRcore")
  expect_identical(recipe$fit_args$fit_args$pcutoff, 0.1)
  expect_identical(recipe$fn_args$fit_fn$name, "fit_drug_response_metrics")
  expect_identical(recipe$input_assay, "Averaged")
  expect_identical(names(gDRutils::get_SE_provenance(fe)$fits$Metrics), "gDR")
  # the rows stand for the recipe by their fit_source
  m <- .tc_metrics(fe)
  expect_true(all(is.na(m$fit_id)))

  repro <- gDRutils::check_reproducibility(fe)
  expect_true(all(repro$reproducible))
  again <- gDRutils::refit_from_provenance(fe, "Metrics", "gDR")
  expect_equal(.tc_metrics(again), m)
  # fitting the same data again gives the same Metrics
  expect_equal(.tc_metrics(.tc_fitted(pcutoff = 0.1)), m)
})

test_that("the time-course object with its standard assays is valid", {
  fe <- .tc_fitted()
  expect_no_error(gDRutils::validate_SE(fe))
  mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = stats::setNames(list(fe), tc_name))
  expect_no_error(gDRutils::validate_MAE(mae))
})

test_that("runDrugResponseProcessingPipeline normalizes, averages and fits time-course data for the windows", {
  input <- .tc_input()
  msgs <- testthat::capture_messages(
    mae <- .tc_quiet(runDrugResponseProcessingPipeline(data.table::copy(input), nested_confounders = "Barcode",
                                                       periods = .tc_periods))
  )
  expect_false(any(grepl("stops at the LogFoldChange", msgs)))
  expect_equal(names(MultiAssayExperiment::experiments(mae)), tc_name)
  se <- mae[[tc_name]]
  expect_equal(SummarizedExperiment::assayNames(se),
               c("RawTreated", "Controls", "LogFoldChange", "Normalized", "Averaged", "Metrics"))

  # the hand-computed values: DrugA at 0.1 has RV 0.7857 and 0.4247 and GR 0.4142 in the windows
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Averaged"))
  a <- av[DrugName == "DrugA" & Concentration == 0.1 & DrugName_2 == "vehicle"]
  expect_equal(a[normalization_type == "RV" & period == "early", x], 0.7857)
  expect_equal(a[normalization_type == "RV" & period == "late", x], 0.4247)
  expect_equal(a[normalization_type == "GR", x], c(0.4142, 0.4142))
  # and the arm of the combination has the partner alone as upper asymptote
  m <- .tc_metrics(se)
  expect_equal(m[DrugName == "DrugA" & DrugName_2 == "DrugB" & normalization_type == "RV" &
                   period == "early", x_0], 0.7857)

  # the windows are in the settings of the normalize step, and the object is valid
  expect_identical(gDRutils::get_SE_provenance(se)$steps$normalize$settings$periods, .tc_periods)
  expect_no_error(gDRutils::validate_MAE(mae))

  # the same SE as the steps one after another, record_id aside
  .drop_record_id <- function(dt) dt[, setdiff(names(dt), "record_id"), with = FALSE]
  se_ref <- .tc_fitted(input, periods = .tc_periods)
  for (assay_name in SummarizedExperiment::assayNames(se_ref)) {
    expect_equal(
      .drop_record_id(gDRutils::convert_se_assay_to_dt(se, assay_name)),
      .drop_record_id(gDRutils::convert_se_assay_to_dt(se_ref, assay_name)),
      ignore_attr = TRUE
    )
  }

  # no periods is one window over the whole series
  mae_all <- .tc_quiet(suppressMessages(runDrugResponseProcessingPipeline(data.table::copy(input),
                                                                          nested_confounders = "Barcode")))
  av_all <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(mae_all[[tc_name]], "Averaged"))
  expect_identical(unique(av_all$period), "all")
  expect_equal(av_all[DrugName == "DrugA" & Concentration == 0.1 & DrugName_2 == "vehicle" &
                        normalization_type == "RV", x], 0.6309)
  expect_identical(unique(.tc_metrics(mae_all[[tc_name]])$period), "all")
})

test_that("a partial run of the pipeline starts from the average or the fit step of time-course data", {
  input <- .tc_input()
  p_dir <- file.path(tempdir(), "tc_partial")
  dir.create(p_dir)
  on.exit(unlink(p_dir, TRUE), add = TRUE)
  mae1 <- .tc_quiet(suppressMessages(runDrugResponseProcessingPipeline(
    data.table::copy(input), nested_confounders = "Barcode", data_dir = p_dir, periods = .tc_periods
  )))
  for (step in c("average_SE", "fit_SE")) {
    mae2 <- .tc_quiet(suppressMessages(runDrugResponseProcessingPipeline(
      data.table::copy(input), nested_confounders = "Barcode", data_dir = p_dir,
      partial_run = TRUE, start_from = step, periods = .tc_periods
    )))
    expect_equal(SummarizedExperiment::assayNames(mae2[[tc_name]]),
                 SummarizedExperiment::assayNames(mae1[[tc_name]]))
    for (assay_name in c("Normalized", "Averaged", "Metrics")) {
      expect_equal(gDRutils::convert_se_assay_to_dt(mae2[[tc_name]], assay_name),
                   gDRutils::convert_se_assay_to_dt(mae1[[tc_name]], assay_name),
                   ignore_attr = TRUE)
    }
  }
})

test_that("fit_SE.timecourse is not affected by the standard assays of the object", {
  tc_periods <- list(early = c(0, 48), late = c(48, 96))
  norm_map <- c(early = "None", late = "early")
  se_std <- .tc_fitted()
  # the same object as before the standard assays: RawTreated, Controls and LogFoldChange
  se_old <- se_std
  SummarizedExperiment::assays(se_old) <- SummarizedExperiment::assays(se_old)[
    c("RawTreated", "Controls", "LogFoldChange")]
  S4Vectors::metadata(se_old)$provenance$fits <- NULL
  fit_new <- suppressWarnings(fit_SE.timecourse(se_std, periods = tc_periods, normalization_map = norm_map))
  fit_old <- suppressWarnings(fit_SE.timecourse(se_old, periods = tc_periods, normalization_map = norm_map))
  for (assay_name in c("GrowthRates", "Metrics")) {
    expect_equal(gDRutils::convert_se_assay_to_dt(fit_new, assay_name),
                 gDRutils::convert_se_assay_to_dt(fit_old, assay_name))
  }
  expect_setequal(.tc_metrics(fit_new)$normalization_type, "NGR")
  # the recipe of the growth-rate fit replaces the one of the standard fit and can be run again
  expect_identical(gDRutils::get_fit_provenance(fit_new, "Metrics", "gDR")$called_by, "apply_fit")
  expect_true(all(gDRutils::check_reproducibility(fit_new)$reproducible))
})
