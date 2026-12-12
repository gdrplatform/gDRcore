# The experiment-type registry from the side of gDRcore: the copies that gDRcore keeps of a type (the
# nested identifiers by data type and the assays by pipeline step) must agree with the records, and the
# registry must agree with itself. The checks are in helper-experiment_type_consistency.R, the same file
# as in gDRutils, where the golden objects of gDRtestData are checked and each check is broken on purpose.
# Everything is read from the public API of the registry, and no test names a type or pins the value of a
# record: what to expect comes from the records, so that the tests hold for the registry as it is today and
# for a registry that changed a record.
#
# Always on: the structural loop, the copies that gDRcore keeps, and the tests that break each copy on
# purpose. Opt-in (GDR_REGRESSION_GATE=true, see helper-regression_gate.R): the comparison of the records with
# what the pipeline writes (it regenerates datasets, and it depends on the code of the installed gDRutils).
#
# gDRcore may be installed with a gDRutils older than the registry: then there is nothing to check.
skip_if_no_registry <- function() {
  testthat::skip_if_not(exists("get_experiment_types", envir = asNamespace("gDRutils"), inherits = FALSE),
                        "the installed gDRutils has no experiment-type registry")
}

# the built-in records: a record that was registered in the session carries the bodies of its fit profiles
builtin_records <- function() Filter(function(r) is.null(r[["profiles"]]), gDRutils::get_experiment_types())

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
  models <- vapply(c("sa", "combo"), gDRutils::get_supported_experiments, character(1), USE.NAMES = FALSE)
  list(nested = .get_default_nested_identifiers(),
       step_assays = stats::setNames(lapply(models, created), models))
}

# Where those copies disagree with the records, in the same form as experiment_type_violations(). A data
# model is checked against its own record and against the legacy records that read its objects (the group
# of a legacy record is the data model).
gdrcore_copy_violations <- function(records, nested, step_assays) {
  v <- .violations_collector()
  for (nm in names(nested)) {
    if (!nm %in% names(records)) {
      v$add(nm, "gDRcore has nested identifiers for a type that has no record")
      next
    }
    roles <- as.character(unlist(gDRutils::get_env_identifiers(records[[nm]]$nested_roles, simplify = FALSE)))
    if (!identical(as.character(nested[[nm]]), roles)) {
      v$add(nm, "the nested identifiers of gDRcore (", toString(nested[[nm]]),
            ") differ from the nested roles of the record (", toString(records[[nm]]$nested_roles),
            ", that is ", toString(roles), ")")
    }
  }
  for (nm in names(records)) {
    if (records[[nm]]$status == "live" && !nm %in% names(nested)) {
      v$add(nm, "gDRcore has no nested identifiers for the live type")
    }
  }
  for (model in names(step_assays)) {
    for (nm in names(Filter(function(r) identical(r[["group"]], model), records))) {
      declared <- unlist(records[[nm]]$assays, use.names = FALSE)
      miss <- setdiff(step_assays[[model]], declared)
      if (length(miss)) v$add(nm, "the pipeline creates ", toString(miss), ", which the record does not declare")
      miss <- setdiff(declared, step_assays[[model]])
      if (length(miss)) {
        v$add(nm, "the record declares ", toString(miss), ", which the pipeline (data model ", model,
              ") does not create")
      }
    }
    if (!model %in% names(records)) v$add(model, "the pipeline creates assays for a data model that has no record")
  }
  v$get()
}

####
# Always on
####

test_that("the registry that gDRcore runs against agrees with itself", {
  skip_if_no_registry()
  records <- builtin_records()
  expect_gt(length(records), 0L)
  v <- experiment_type_violations(records, gDRutils::get_fit_profiles(), names(gDRutils::get_default_identifiers()),
                                  schema_enum())
  expect_true(length(v) == 0L, info = paste(c("the copies of a type disagree:", v), collapse = "\n"))
})

test_that("the copies that gDRcore keeps of a type agree with the records", {
  skip_if_no_registry()
  copies <- gdrcore_copies()
  expect_gt(length(copies$nested), 0L)
  v <- gdrcore_copy_violations(builtin_records(), copies$nested, copies$step_assays)
  expect_true(length(v) == 0L, info = paste(c("the copies of a type disagree:", v), collapse = "\n"))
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
  for (nm in names(copies$nested)) {
    expected <- paste0("^", nm, ": the nested identifiers of gDRcore")
    # an identifier that the record does not nest by, and a role that was renamed
    expect_match(violations(nested_of(nm, c(copies$nested[[nm]], "Extra")), copies$step_assays), expected, all = FALSE)
    expect_match(violations(nested_of(nm, "Dose"), copies$step_assays), expected, all = FALSE)
    # a live type that gDRcore forgot
    expect_match(violations(copies$nested[setdiff(names(copies$nested), nm)], copies$step_assays),
                 paste0("^", nm, ": gDRcore has no nested identifiers"), all = FALSE)
  }
  # a type that gDRcore knows and the registry does not
  nested <- c(copies$nested, list(biochemical = copies$nested[[1]]))
  expect_match(violations(nested, copies$step_assays), "^biochemical: gDRcore has nested identifiers for a type",
               all = FALSE)

  # the assays by pipeline step: one that the pipeline stops creating, and one that no record declares
  for (model in names(copies$step_assays)) {
    steps <- copies$step_assays
    lost <- steps[[model]][[1]]
    steps[[model]] <- setdiff(steps[[model]], lost)
    expect_match(violations(copies$nested, steps), paste0("^", model, ": the record declares .*", lost), all = FALSE)
    steps <- copies$step_assays
    steps[[model]] <- c(steps[[model]], "NotAnAssay")
    v <- violations(copies$nested, steps)
    expect_match(v, paste0("^", model, ": the pipeline creates NotAnAssay"), all = FALSE)
    # a legacy record that reads the objects of the data model keeps the same lists: it is named as well
    legacy <- setdiff(names(Filter(function(r) identical(r[["group"]], model), records)), model)
    for (nm in legacy) expect_match(v, paste0("^", nm, ": the pipeline creates NotAnAssay"), all = FALSE)
  }
})

####
# Opt-in: the records against what the pipeline writes (GDR_REGRESSION_GATE=true)
####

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

# what the pipeline of this gDRcore writes, in the form experiment_object_violations() reads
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
  # a legacy record: no pipeline writes the type any more (the data are combination experiments); its
  # objects were those of the record that its group names, with a partner drug in rowData
  for (rec in Filter(function(r) identical(r[["status"]], "legacy"), builtin_records())) {
    observed[[rec[["name"]]]] <- observed[[rec[["group"]]]]
  }
  # time-course: the assays of the pipeline, then the metrics and the normalizations of the Metrics assay
  # of the second stage, which lives in the SE of fit_SE.timecourse()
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

test_that("what the pipeline writes agrees with the records of every built-in type", {
  require_gate_package("gDRtestData")
  skip_if_no_registry()
  records <- builtin_records()
  observed <- pipeline_objects()$observed
  expect_true(all(vapply(observed[names(records)], length, integer(1)) > 0L))
  v <- experiment_object_violations(records, observed)
  expect_true(length(v) == 0L, info = paste(c("an object and its record disagree:", v), collapse = "\n"))
})

test_that("every fit profile of a time-course record reads an assay that the plate holds", {
  require_gate_package("gDRtestData")
  skip_if_no_registry()
  rec <- gDRutils::get_experiment_type("time-course")
  plate <- pipeline_objects()$plate
  held <- union(SummarizedExperiment::assayNames(plate$pipeline), SummarizedExperiment::assayNames(plate$fitted))
  inputs <- vapply(rec$fit_profiles, function(p) gDRutils::get_fit_profile(p)$input_assay, character(1))
  expect_true(all(inputs %in% held), info = paste("the plate holds", toString(held), "but the profiles read",
                                                  toString(inputs)))
})

test_that("the check notices when what the pipeline writes loses an assay, a metric or a normalization", {
  require_gate_package("gDRtestData")
  skip_if_no_registry()
  records <- builtin_records()
  observed <- pipeline_objects()$observed
  for (nm in names(records)) {
    lost <- records[[nm]]$required_assays[[1]]
    changed <- observed
    changed[[nm]][[1]]$assays <- setdiff(changed[[nm]][[1]]$assays, lost)
    expect_match(experiment_object_violations(records, changed),
                 paste0("^", nm, ": .*lacks the required assays ", lost), all = FALSE)
    metric <- vapply(records[[nm]]$metrics, function(m) m$name, character(1))
    if (length(metric)) {
      changed <- observed
      changed[[nm]][[length(changed[[nm]])]]$metrics <- setdiff(changed[[nm]][[length(changed[[nm]])]]$metrics,
                                                                metric[[1]])
      expect_match(experiment_object_violations(records, changed),
                   paste0("^", nm, ": .*no Metrics column for the declared metrics ", metric[[1]]), all = FALSE)
    }
    changed <- observed
    changed[[nm]][[1]]$normalizations <- c(changed[[nm]][[1]]$normalizations, "ZZ")
    expect_match(experiment_object_violations(records, changed), paste0("^", nm, ": .*holds the normalizations .*ZZ"),
                 all = FALSE)
  }
})
