# The functions that take an SE read it with the identifiers the SE stores and leave the
# session identifiers as they found them (see helper-session.R).

test_that("normalize_SE leaves the session identifiers alone, on success and on error", {
  se <- gDRutils::get_synthetic_data("finalMAE_small")[["single-agent"]]
  expect_session_unchanged(suppressWarnings(normalize_SE(se, data_type = "single-agent")))
  expect_session_unchanged(expect_error(normalize_SE(se, data_type = "single-agent", control_assay = "nope")))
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
  expect_equal(as.data.frame(to_dt(got)), as.data.frame(to_dt(ref)), ignore_attr = TRUE)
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
  input_data <- input_data[input_data$CellLineName %in% unique(input_data$CellLineName)[1] &
                             input_data$DrugName_2 %in% gDRutils::get_env_identifiers("untreated_tag"), ]
  # the columns the guard session (helper-session.R) names
  data.table::setnames(input_data, c("clid", "Gnumber", "DrugName"), c("CellID", "DrugID", "DrugLabel"))

  gDRutils::local_identifiers(.GUARD_SESSION_IDS)
  expect_identical(gDRutils::get_env_identifiers("cellline"), "CellID")
  suppressWarnings(purrr::quietly(runDrugResponseProcessingPipeline)(input_data))
  expect_identical(gDRutils::get_env_identifiers("cellline"), "clid")
})
