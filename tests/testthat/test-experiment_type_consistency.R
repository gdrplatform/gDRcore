# One loop over the experiment-type registry from the side of the pipeline: for every built-in type
# (the live ones and the legacy co-dilution record) the objects that the gDRcore pipeline writes must
# hold what the record declares, and the copies that gDRcore keeps of the type (the nested identifiers
# and the assays by pipeline step) must agree with the record. The check is
# experiment_type_violations() in helper-experiment_type_consistency.R, the same file as in gDRutils,
# where the golden objects of gDRtestData and the schema enum are checked. The second half of this
# file breaks each copy on purpose and expects the check to notice.
#
# gDRcore may be installed with a gDRutils older than the registry: then there is nothing to check.
skip_if_no_registry <- function() {
  testthat::skip_if_not(exists("get_experiment_types", envir = asNamespace("gDRutils"), inherits = FALSE),
                        "the installed gDRutils has no experiment-type registry")
}

# the synthetic time-course plate of test-runDrugResponseProcessingPipeline.R, through the pipeline
# and through the two stages of fit_SE.timecourse()
time_course_plate <- function() {
  tc_name <- gDRutils::get_supported_experiments("time-course")
  mae <- suppressMessages(runDrugResponseProcessingPipeline(gate_time_course_input(), nested_confounders = "Barcode"))
  se <- mae[[tc_name]]
  se_fit <- suppressMessages(suppressWarnings(fit_SE.timecourse(
    se, periods = list(early = c(0, 48), late = c(48, 96)), normalization_map = c(early = "None", late = "early"))))
  list(pipeline = se, fitted = se_fit)
}

.pipeline_cache <- new.env(parent = emptyenv())

# what the pipeline of this gDRcore writes, in the form experiment_type_violations() reads
pipeline_objects <- function() {
  if (!is.null(.pipeline_cache$value)) return(.pipeline_cache$value)
  gen <- function(name) {
    set.seed(2)
    suppressWarnings(suppressMessages(get(name, envir = asNamespace("gDRcore"))(cell_lines, drugs, save = FALSE)))
  }
  sa_name <- gDRutils::get_supported_experiments("sa")
  combo_name <- gDRutils::get_supported_experiments("combo")
  tc_name <- gDRutils::get_supported_experiments("time-course")
  observed <- list()
  observed[[sa_name]] <- list(summarize_experiment(gen("generateNoNoiseRawData")[[sa_name]],
                                                   "generateNoNoiseRawData single-agent"))
  observed[[combo_name]] <- list(summarize_experiment(gen("generateComboMatrixSmall")[[combo_name]],
                                                      "generateComboMatrixSmall combination"))
  # the legacy co-dilution record: no pipeline writes the type any more (the data are combination
  # experiments); its objects were single-agent experiments with a partner drug in rowData
  observed[["co-dilution"]] <- observed[[sa_name]]
  # time-course: the assays of the pipeline are the declared ones; the metrics and the normalizations
  # are those of the Metrics assay of the second stage, which lives in the SE of fit_SE.timecourse()
  plate <- time_course_plate()
  tc <- summarize_experiment(plate$pipeline, "time-course plate (pipeline)")
  fitted <- summarize_experiment(plate$fitted, "time-course plate (fit_SE.timecourse)")
  observed[[tc_name]] <- list(
    tc,
    list(label = fitted$label, assays = tc$assays, metrics = fitted$metrics,
         normalizations = names(table(gDRutils::convert_se_assay_to_dt(plate$fitted, "Metrics")$normalization_type))))
  .pipeline_cache$value <- list(observed = observed, plate = plate)
  .pipeline_cache$value
}

builtin_records <- function() {
  recs <- gDRutils::get_experiment_types()
  recs[intersect(names(recs), gDRutils:::.builtin_experiment_types())]
}

schema_enum <- function() {
  path <- file.path(system.file("schemas", package = "gDRutils"), "mae.json")
  as.character(unlist(jsonlite::read_json(path)$properties$experiment_names$items$enum))
}

# The copies that gDRcore keeps of a type: the nested identifiers by data type, and the assays that
# the pipeline creates by data model (single-agent and combination).
gdrcore_copies <- function() {
  steps <- get_pipeline_steps()
  created <- function(model) {
    as.character(unlist(lapply(steps, function(s) get_assays_per_pipeline_step(s, model, "created"))))
  }
  list(nested = .get_default_nested_identifiers(),
       step_assays = list("single-agent" = created("single-agent"), combination = created("combination")))
}

# Where those copies disagree with the records, in the same form as experiment_type_violations().
gdrcore_copy_violations <- function(records, nested, step_assays, legacy_of = c("co-dilution" = "single-agent")) {
  out <- character(0)
  add <- function(nm, ...) out <<- c(out, paste0(nm, ": ", paste0(...)))
  for (nm in names(nested)) {
    if (!nm %in% names(records)) {
      add(nm, "gDRcore has nested identifiers for a type that has no record")
      next
    }
    roles <- as.character(unlist(gDRutils::get_env_identifiers(records[[nm]]$nested_roles, simplify = FALSE)))
    if (!identical(as.character(nested[[nm]]), roles)) {
      add(nm, "the nested identifiers of gDRcore (", toString(nested[[nm]]),
          ") differ from the nested roles of the record (", toString(records[[nm]]$nested_roles),
          ", that is ", toString(roles), ")")
    }
  }
  for (nm in names(records)) {
    if (records[[nm]]$status == "live" && !nm %in% names(nested)) {
      add(nm, "gDRcore has no nested identifiers for the live type")
    }
  }
  for (model in names(step_assays)) {
    for (nm in c(model, names(legacy_of)[legacy_of == model])) {
      declared <- unlist(records[[nm]]$assays, use.names = FALSE)
      miss <- setdiff(step_assays[[model]], declared)
      if (length(miss)) add(nm, "the pipeline creates ", toString(miss), ", which the record does not declare")
      miss <- setdiff(declared, step_assays[[model]])
      if (length(miss)) {
        add(nm, "the record declares ", toString(miss), ", which the pipeline (data model ", model, ") does not create")
      }
    }
  }
  out
}

pipeline_violations <- function(x, unobserved = character(0)) {
  experiment_type_violations(x$records, x$profiles, x$roles, x$schema_enum, x$observed, unobserved)
}

pipeline_inputs <- function() {
  skip_if_no_registry()
  list(records = builtin_records(), profiles = gDRutils::get_fit_profiles(),
       roles = names(gDRutils::get_default_identifiers()), schema_enum = schema_enum(),
       observed = pipeline_objects()$observed)
}

test_that("what the pipeline writes agrees with the records of every built-in type", {
  x <- pipeline_inputs()
  expect_identical(names(x$records), c("single-agent", "combination", "co-dilution", "time-course"))
  expect_true(all(vapply(x$observed[names(x$records)], length, integer(1)) > 0L))
  v <- pipeline_violations(x)
  expect_true(length(v) == 0L, info = paste(c("the copies of a type disagree:", v), collapse = "\n"))
})

test_that("the time-course plate holds the assays of the record and feeds both fit profiles", {
  skip_if_no_registry()
  plate <- pipeline_objects()$plate
  rec <- gDRutils::get_experiment_type("time-course")
  expect_identical(SummarizedExperiment::assayNames(plate$pipeline), unlist(rec$assays, use.names = FALSE))
  expect_true(all(rec$required_assays %in% SummarizedExperiment::assayNames(plate$pipeline)))
  # the record breaks one invariant on purpose: the input assay of the second profile is not a declared
  # assay because it lives in the SE of the second stage (the description of the record says so)
  expect_identical(rec$invariant_exceptions, "fit_profile_input_assays_declared")
  inputs <- vapply(rec$fit_profiles, function(p) gDRutils::get_fit_profile(p)$input_assay, character(1))
  expect_identical(unname(inputs), c("LogFoldChange", "GrowthRates"))
  expect_true("LogFoldChange" %in% SummarizedExperiment::assayNames(plate$pipeline))
  expect_false("GrowthRates" %in% SummarizedExperiment::assayNames(plate$pipeline))
  expect_true("GrowthRates" %in% SummarizedExperiment::assayNames(plate$fitted))
  expect_true("Metrics" %in% SummarizedExperiment::assayNames(plate$fitted))
})

test_that("the copies that gDRcore keeps of a type agree with the records", {
  skip_if_no_registry()
  copies <- gdrcore_copies()
  expect_identical(names(copies$nested), c("single-agent", "combination", "time-course"))
  v <- gdrcore_copy_violations(builtin_records(), copies$nested, copies$step_assays)
  expect_true(length(v) == 0L, info = paste(c("the copies of a type disagree:", v), collapse = "\n"))
})

####
# Each copy broken on purpose: the check must name the copy
####

# What the broken copy adds to the violations that the real copies already have.
broken_pipeline_copy <- function(what, change, type, expected) {
  x <- change(pipeline_inputs())
  v <- setdiff(pipeline_violations(x), pipeline_violations(pipeline_inputs()))
  hits <- grep(expected, v, value = TRUE)
  expect_gt(length(hits), 0L, label = paste0("a violation matching '", expected, "' after: ", what,
                                              " (got: ", paste(v, collapse = " | "), ")"))
  expect_true(all(startsWith(hits, paste0(type, ": "))), info = what)
}

test_that("the check fails when the plate lacks an assay, a metric or a normalization the record declares", {
  tc <- gDRutils::get_supported_experiments("time-course")
  broken_pipeline_copy("the plate loses LogFoldChange", function(x) {
    x$observed[[tc]][[1]]$assays <- setdiff(x$observed[[tc]][[1]]$assays, "LogFoldChange")
    x
  }, tc, "lacks the required assays LogFoldChange")
  broken_pipeline_copy("the plate gains an assay the record does not declare", function(x) {
    x$observed[[tc]][[1]]$assays <- c(x$observed[[tc]][[1]]$assays, "GrowthRates")
    x
  }, tc, "holds the assays GrowthRates, which the record does not declare")
  broken_pipeline_copy("the Metrics of the second stage lose ec50", function(x) {
    x$observed[[tc]][[2]]$metrics <- setdiff(x$observed[[tc]][[2]]$metrics, "ec50")
    x
  }, tc, "no Metrics column for the declared metrics ec50")
  broken_pipeline_copy("the record declares GR instead of NGR for time-course", function(x) {
    x$records[[tc]]$normalizations[[1]]$id <- "GR"
    x
  }, tc, "holds the normalizations NGR but the record declares GR")
  broken_pipeline_copy("the time-course profile is renamed", function(x) {
    names(x$profiles)[names(x$profiles) == "time-course-metrics"] <- "time-course-metrics-x"
    x
  }, tc, "fit profile 'time-course-metrics' does not exist")
  broken_pipeline_copy("the schema enum loses time-course", function(x) {
    x$schema_enum <- setdiff(x$schema_enum, tc)
    x
  }, tc, "schema enum .* does not list the type")
})

test_that("the check fails when the pipeline writes an assay the single-agent or combination record lacks", {
  sa <- gDRutils::get_supported_experiments("sa")
  combo <- gDRutils::get_supported_experiments("combo")
  broken_pipeline_copy("the single-agent record loses Controls", function(x) {
    x$records[[sa]]$assays$controls <- character(0)
    x
  }, sa, "holds the assays Controls, which the record does not declare")
  broken_pipeline_copy("the combination objects lose isobolograms", function(x) {
    x$observed[[combo]][[1]]$assays <- setdiff(x$observed[[combo]][[1]]$assays, "isobolograms")
    x
  }, combo, "lacks the declared assays isobolograms")
  broken_pipeline_copy("the combination objects lose the Metrics columns h and r2", function(x) {
    x$observed[[combo]][[1]]$metrics <- setdiff(x$observed[[combo]][[1]]$metrics, c("h", "r2"))
    x
  }, combo, "no Metrics column for the declared metrics h, r2")
  # the legacy record is read against the single-agent objects: a change of those reaches it too
  broken_pipeline_copy("the single-agent objects lose Metrics, seen from the legacy record", function(x) {
    x$observed[["co-dilution"]][[1]]$assays <- setdiff(x$observed[["co-dilution"]][[1]]$assays, "Metrics")
    x
  }, "co-dilution", "lacks the declared assays Metrics")
})

test_that("the check fails when a copy that gDRcore keeps disagrees with the record", {
  skip_if_no_registry()
  copies <- gdrcore_copies()
  records <- builtin_records()
  violations <- function(...) gdrcore_copy_violations(records, ...)
  nested_of <- function(nm, value) {
    n <- copies$nested
    n[[nm]] <- value
    n
  }
  conc <- gDRutils::get_env_identifiers("concentration")

  v <- violations(nested_of("combination", conc), copies$step_assays)
  expect_match(v, "^combination: the nested identifiers of gDRcore .* differ from the nested roles", all = FALSE)
  v <- violations(nested_of("time-course", c(conc, "Time")), copies$step_assays)
  expect_match(v, "^time-course: the nested identifiers of gDRcore", all = FALSE)
  # a role that was renamed
  v <- violations(nested_of("single-agent", "Dose"), copies$step_assays)
  expect_match(v, "^single-agent: the nested identifiers of gDRcore", all = FALSE)
  # a live type that gDRcore forgot, and a type that gDRcore knows and the registry does not
  expect_match(violations(copies$nested[-1], copies$step_assays), "^single-agent: gDRcore has no nested identifiers",
               all = FALSE)
  nested <- c(copies$nested, list(biochemical = conc))
  expect_match(violations(nested, copies$step_assays), "^biochemical: gDRcore has nested identifiers for a type",
               all = FALSE)

  # the assays by pipeline step
  steps <- copies$step_assays
  steps[["combination"]] <- setdiff(steps[["combination"]], "scores")
  expect_match(violations(copies$nested, steps), "^combination: the record declares scores", all = FALSE)
  steps <- copies$step_assays
  steps[["single-agent"]] <- c(steps[["single-agent"]], "excess")
  v <- violations(copies$nested, steps)
  expect_match(v, "^single-agent: the pipeline creates excess", all = FALSE)
  # the legacy record keeps the single-agent lists: it is named as well
  expect_match(v, "^co-dilution: the pipeline creates excess", all = FALSE)
})
