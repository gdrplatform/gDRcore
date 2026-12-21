# runDrugResponseProcessingPipeline() runs the steps of the group of an experiment type
# (.pipeline_steps_of()): a type registered in a built-in group needs no change of the package, and a
# type in a group of its own needs its record and the steps of its group.

# A small single-agent plate without noise, as the raw data of the one experiment of an MAE: with
# split_data = FALSE the pipeline keeps the name of the experiment instead of detecting the type.
.dispatch_plate <- function() {
  set.seed(42)
  gDRtestData::prepareMergedData(gDRtestData::create_synthetic_cell_lines()[2:3, ],
                                 gDRtestData::create_synthetic_drugs()[2:3, ], 0)
}

.dispatch_run <- function(name, df = .dispatch_plate()) {
  se <- SummarizedExperiment::SummarizedExperiment(metadata = list(experiment_raw_data = df))
  mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = stats::setNames(list(se), name))
  suppressWarnings(suppressMessages(runDrugResponseProcessingPipeline(mae, split_data = FALSE)))
}

# a type with the record of single-agent under another name and group
.register_dispatch_toy <- function(group) {
  rec <- gDRutils::get_experiment_type(gDRutils::get_supported_experiments("sa"))
  gDRutils::register_experiment_type(
    "toy", "toy", nested_roles = rec[["nested_roles"]], assays = rec[["assays"]],
    fit_profiles = rec[["fit_profiles"]], group = group
  )
}

test_that("the built-in groups have the steps of the pipeline", {
  steps <- .builtin_pipeline_steps()
  expect_setequal(names(steps), names(gDRutils::get_experiment_groups()))
  for (group in names(steps)) {
    expect_identical(names(steps[[group]]), get_pipeline_steps(), info = group)
  }
  combo <- data_model(gDRutils::get_supported_experiments("combo"))
  expect_identical(steps[[combo]][["fit_SE"]][["fun"]], fit_SE.combinations)
  # co-dilution, a legacy type of the single-agent group, runs the single-agent steps
  expect_equal(.pipeline_steps_of(gDRutils::get_supported_experiments("cd")),
               steps[[data_model(gDRutils::get_supported_experiments("sa"))]])
})

test_that("a type registered in the single-agent group runs the single-agent steps", {
  testthat::skip_if_not_installed("gDRtestData")
  gDRutils::local_experiment_types()
  .register_dispatch_toy(data_model(gDRutils::get_supported_experiments("sa")))

  df <- .dispatch_plate()
  toy <- .dispatch_run("toy", df)
  sa <- .dispatch_run(gDRutils::get_supported_experiments("sa"), df)
  expect_identical(names(toy), "toy")
  for (assay in c("Normalized", "Averaged", "Metrics")) {
    expect_equal(gDRutils::convert_se_assay_to_dt(toy[["toy"]], assay),
                 gDRutils::convert_se_assay_to_dt(sa[[1]], assay), info = assay)
  }
})

test_that("a type in a group of its own runs the steps set for its group", {
  testthat::skip_if_not_installed("gDRtestData")
  gDRutils::local_experiment_types()
  .register_dispatch_toy("toy-group")

  expect_error(.dispatch_run("toy"), "no pipeline steps for the group 'toy-group'")

  # the single-agent steps without the fit, which passes the averaged object on
  steps <- .builtin_pipeline_steps()[[data_model(gDRutils::get_supported_experiments("sa"))]]
  steps["fit_SE"] <- list(NULL)
  toy <- .with_pipeline_steps("toy-group", steps, .dispatch_run("toy"))
  expect_identical(names(toy), "toy")
  expect_true("Averaged" %in% SummarizedExperiment::assayNames(toy[["toy"]]))
  expect_false("Metrics" %in% SummarizedExperiment::assayNames(toy[["toy"]]))
  # the steps of the group are gone afterwards
  expect_error(.pipeline_steps_of("toy"), "no pipeline steps for the group 'toy-group'")

  expect_error(.with_pipeline_steps("toy-group", steps[-1], NULL))
})
