# The functions that take an SE read it with the identifiers the SE stores and leave the
# session identifiers as they found them (see helper-session.R).

test_that("normalize_SE leaves the session identifiers alone, on success and on error", {
  se <- gDRutils::get_synthetic_data("finalMAE_small")[["single-agent"]]
  expect_session_unchanged(suppressWarnings(normalize_SE(se, data_type = "single-agent")))
  expect_session_unchanged(expect_error(normalize_SE(se, data_type = "single-agent", control_assay = "nope")))
})

# Time-course data: the normalization reads the duration column, the barcode and the well
# position, all of which the SE names.
.tc_input_dt <- function() {
  layout <- rbind(
    data.table::data.table(Gnumber = "vehicle", Concentration = 0, replicate = 1:4),
    data.table::CJ(Gnumber = c("DrugA", "DrugB"), Concentration = c(0.01, 0.1, 1, 10), replicate = 1:2)
  )
  layout[, `:=`(WellRow = LETTERS[seq_len(.N)], WellColumn = "1", DrugName = Gnumber,
                drug_moa = "unknown", clid = "CL1", CellLineName = "CL1", Barcode = "PLATE1")]
  input_dt <- layout[, list(Duration = seq(0, 72, 12)), by = names(layout)]
  potency <- c(vehicle = Inf, DrugA = 0.1, DrugB = 1)
  input_dt[, ReadoutValue := 1000 * 2 ^ (Duration / 24 *
                                           (1 - Concentration / (Concentration + potency[Gnumber])))]
  input_dt[, replicate := NULL]
}

test_that("normalize_SE normalizes time-course data by the duration column the SE names, not the session's", {
  tc_name <- gDRutils::get_supported_experiments("time-course")
  se <- suppressMessages(create_SE(.tc_input_dt(), data_type = tc_name))
  custom <- .with_custom_identifiers(se, list(duration = "Time_h"))
  expect_true("Time_h" %in% names(gDRutils::convert_se_assay_to_dt(custom, "RawTreated")))
  expect_false("Duration" %in% names(gDRutils::convert_se_assay_to_dt(custom, "RawTreated")))

  ref <- gDRutils::convert_se_assay_to_dt(normalize_SE(se, data_type = tc_name), "LogFoldChange")
  got <- expect_session_unchanged(
    normalize_SE(custom, data_type = tc_name), gDRutils::get_default_identifiers()
  )
  got <- gDRutils::convert_se_assay_to_dt(got, "LogFoldChange")
  expect_identical(NROW(got), NROW(ref))
  expect_identical(got$Time_h, ref$Duration)
  expect_equal(got$LogFoldChange, ref$LogFoldChange)
})

test_that("apply_combo_scores leaves the session identifiers alone, on success and on error", {
  se <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")[[gDRutils::get_supported_experiments("combo")]]
  expect_session_unchanged(suppressWarnings(apply_combo_scores(se, excess_assay = "excess")))
  expect_session_unchanged(expect_error(apply_combo_scores(se, averaged_assay = "nope")))
})

test_that("apply_combo_scores reads the concentration columns the SE names, not the session's", {
  se <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")[[gDRutils::get_supported_experiments("combo")]]
  custom <- .with_custom_identifiers(se, list(concentration = "Conc_uM", concentration2 = "Conc_uM_2"))
  expect_true("Conc_uM" %in% names(gDRutils::convert_se_assay_to_dt(custom, "Averaged")))

  ref <- suppressWarnings(apply_combo_scores(se))
  got <- expect_session_unchanged(suppressWarnings(apply_combo_scores(custom)))
  to_dt <- function(x) gDRutils::convert_se_assay_to_dt(x, "scores")
  expect_equal(data.table::as.data.table(to_dt(got)), data.table::as.data.table(to_dt(ref)), ignore_attr = TRUE)
})


# Known leak. The pipeline puts the session back to the defaults when it finishes, not to what
# the caller had. The test records that: when it is fixed, `cellline` is "CellID" afterwards and
# the last expectation fails; change it to expect the caller's value (and the test to
# expect_session_unchanged()).
test_that("known leak: runDrugResponseProcessingPipeline resets the session to the defaults", {
  dataDir <- system.file("extdata", "data1", package = "gDRimport")
  l_data <- purrr::quietly(gDRimport::load_data)(
    list.files(dataDir, pattern = "manifest", full.names = TRUE),
    list.files(dataDir, pattern = "Template", full.names = TRUE),
    list.files(dataDir, pattern = "^RawData", full.names = TRUE)
  )
  input_data <- purrr::quietly(merge_data)(
    l_data$result$manifest, l_data$result$treatments, l_data$result$data
  )$result
  # the names the defaults give, so that the test follows them
  defaults <- gDRutils::get_default_identifiers()
  input_data <- input_data[input_data[[defaults$cellline_name]] %in%
                             unique(input_data[[defaults$cellline_name]])[1] &
                             input_data[[defaults$drug_name2]] %in% defaults$untreated_tag, ]
  # the columns the guard session (helper-session.R) names
  data.table::setnames(
    input_data,
    c(defaults$cellline, defaults$drug, defaults$drug_name),
    c(.GUARD_SESSION_IDS$cellline, .GUARD_SESSION_IDS$drug, .GUARD_SESSION_IDS$drug_name)
  )

  gDRutils::local_identifiers(.GUARD_SESSION_IDS)
  expect_identical(gDRutils::get_env_identifiers("cellline"), .GUARD_SESSION_IDS$cellline)
  suppressWarnings(purrr::quietly(runDrugResponseProcessingPipeline)(input_data))
  expect_identical(gDRutils::get_env_identifiers("cellline"), defaults$cellline)
})
