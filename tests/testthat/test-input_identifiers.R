test_that("apply_input_identifiers renames the mapped columns to the defaults", {
  dt <- data.table::data.table(Compound = "D1", Hours = 72, ReadoutValue = 1)
  attr(dt, "gDR_import") <- list(files = "a.csv")
  mapping <- c(Compound = "drug", Hours = "duration")

  out <- apply_input_identifiers(dt, mapping)

  defaults <- gDRutils::get_default_identifiers()
  expect_equal(names(out), c(defaults$drug, defaults$duration, "ReadoutValue"))
  expect_equal(attr(out, "gDR_input_identifiers"), list(Compound = "drug", Hours = "duration"))
  expect_equal(attr(out, "gDR_import"), list(files = "a.csv"))
  # the input is not modified by reference
  expect_equal(names(dt), c("Compound", "Hours", "ReadoutValue"))
})

test_that("apply_input_identifiers stops on a missing mapped column", {
  dt <- data.table::data.table(Compound = "D1", ReadoutValue = 1)
  expect_error(
    apply_input_identifiers(dt, c(Compound = "drug", Hours = "duration")),
    "not found in the data: 'Hours'"
  )
})

test_that("apply_input_identifiers rejects invalid mappings", {
  dt <- data.table::data.table(Compound = "D1", Gnumber = "D2", ReadoutValue = 1)
  expect_error(apply_input_identifiers(dt, c(Compound = "not_an_identifier")), "subset")
  expect_error(apply_input_identifiers(dt, c(Compound = "untreated_tag")), "subset")
  expect_error(apply_input_identifiers(dt, c(Compound = "drug")), "already has column\\(s\\) 'Gnumber'")
  expect_error(apply_input_identifiers(dt, c(Compound = "drug", Gnumber = "drug")), "duplicated")
})

test_that("apply_input_identifiers maps barcode and template to their first default name", {
  dt <- data.table::data.table(PlateID = "P1", Layout = "T1", ReadoutValue = 1)
  out <- apply_input_identifiers(dt, c(PlateID = "barcode", Layout = "template"))
  expect_equal(names(out), c("Barcode", "Template", "ReadoutValue"))
  expect_error(apply_input_identifiers(dt, c(PlateID = "well_position")), "subset")
})

test_that("apply_input_identifiers stops only for identifiers the session also customizes", {
  on.exit(gDRutils::reset_env_identifiers())
  dt <- data.table::data.table(Compound = "D1", ReadoutValue = 1)
  gDRutils::set_env_identifier("untreated_tag", c("DMSO", "untreated"))
  expect_equal(names(apply_input_identifiers(dt, c(Compound = "drug")))[1], "Gnumber")
  gDRutils::set_env_identifier("drug", "Compound")
  expect_error(apply_input_identifiers(dt, c(Compound = "drug")), "custom names for 'drug'")
})

test_that(".translate_input_columns renames only the mapped columns", {
  mapping <- c(Hours = "duration", PlateID = "barcode")
  expect_equal(.translate_input_columns(c("Hours", "PlateID", "Other"), mapping), c("Duration", "Barcode", "Other"))
  expect_equal(.translate_input_columns(character(0), mapping), character(0))
})

load_test_input <- function() {
  dataDir <- system.file("extdata", "data1", package = "gDRimport")
  manifest <- list.files(dataDir, pattern = "manifest", full.names = TRUE)
  template <- list.files(dataDir, pattern = "Template", full.names = TRUE)
  raw_data <- list.files(dataDir, pattern = "^RawData", full.names = TRUE)
  l_data <- purrr::quietly(gDRimport::load_data)(manifest, template, raw_data)$result
  input_data <- purrr::quietly(merge_data)(l_data$manifest, l_data$treatments, l_data$data)$result
  input_data[input_data$CellLineName %in% unique(input_data$CellLineName)[1] &
               input_data$DrugName_2 %in% gDRutils::get_env_identifiers("untreated_tag"), ]
}

test_that("runDrugResponseProcessingPipeline translates the user's column names in the other arguments", {
  custom_data <- load_test_input()
  data.table::setnames(custom_data, c("Duration", "Barcode"), c("Hours", "PlateID"))
  seen <- new.env()
  local_mocked_bindings(run_pipeline_step = function(run_vars, step, se, step_fun, step_args, ...) {
    seen$args <- step_args
    stop("stopped after the arguments")
  })

  expect_error(
    runDrugResponseProcessingPipeline(
      custom_data,
      input_identifiers = c(Hours = "duration", PlateID = "barcode"),
      nested_confounders = "PlateID",
      override_untrt_controls = c(Hours = 72)
    ),
    "stopped after the arguments"
  )
  expect_equal(seen$args$override_untrt_controls, c(Duration = 72))
  expect_equal(seen$args$inl$nested_confounders, "Barcode")
})

test_that("runDrugResponseProcessingPipeline runs on custom column names given in input_identifiers", {
  input_data <- load_test_input()

  mapping <- c(`Cell line` = "cellline_name", Hours = "duration")
  custom_data <- data.table::copy(input_data)
  data.table::setnames(custom_data, c("CellLineName", "Duration"), names(mapping))

  mae_default <- purrr::quietly(runDrugResponseProcessingPipeline)(input_data)$result
  mae_custom <- purrr::quietly(runDrugResponseProcessingPipeline)(custom_data, input_identifiers = mapping)$result

  se <- mae_custom[[gDRutils::get_supported_experiments("sa")]]
  expect_equal(S4Vectors::metadata(se)$input_identifiers, as.list(mapping))
  expect_equal(gDRutils::get_SE_identifiers(se), gDRutils::get_default_identifiers())
  expect_true("CellLineName" %in% names(SummarizedExperiment::colData(se)))
  expect_equal(
    gDRutils::convert_se_assay_to_dt(se, "Metrics"),
    gDRutils::convert_se_assay_to_dt(mae_default[[gDRutils::get_supported_experiments("sa")]], "Metrics")
  )

  # a processed MAE run again keeps the mapping
  mae_again <- purrr::quietly(runDrugResponseProcessingPipeline)(mae_custom)$result
  expect_equal(
    S4Vectors::metadata(mae_again[[gDRutils::get_supported_experiments("sa")]])$input_identifiers,
    as.list(mapping)
  )

  expect_error(
    runDrugResponseProcessingPipeline(mae_custom, input_identifiers = mapping),
    "only supported for a data.table input"
  )
})

test_that(".merge_input_identifiers combines the mappings of the experiments", {
  expect_null(.merge_input_identifiers(list(NULL, NULL)))
  expect_equal(
    .merge_input_identifiers(list(list(Compound = "drug"), NULL, list(Compound = "drug", Hours = "duration"))),
    list(Compound = "drug", Hours = "duration")
  )
  expect_error(
    .merge_input_identifiers(list(list(Compound = "drug"), list(Compound = "drug_name"))),
    "map column\\(s\\) 'Compound' to different"
  )
})

test_that("runDrugResponseProcessingPipeline keeps the mapping for experiments split again from an MAE", {
  mae <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")
  combo <- gDRutils::get_supported_experiments("combo")
  mapping <- list(Compound = "drug", Hours = "duration")
  S4Vectors::metadata(mae[[combo]])$input_identifiers <- mapping
  mae_combo <- MultiAssayExperiment::MultiAssayExperiment(experiments = stats::setNames(list(mae[[combo]]), combo))

  out <- purrr::quietly(runDrugResponseProcessingPipeline)(mae_combo)$result

  expect_true(length(names(out)) > 1)
  for (e in names(out)) {
    expect_equal(S4Vectors::metadata(out[[e]])$input_identifiers, mapping, info = e)
  }
})
