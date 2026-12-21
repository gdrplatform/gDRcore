# The steps of runDrugResponseProcessingPipeline() for each group of experiment types: the group
# field of the record of a type in the experiment-type registry (gDRutils::get_experiment_type()).
# An experiment type runs the steps of its group, so a type registered in a built-in group
# (single-agent, combination or time-course) runs through the pipeline without a change of the
# package. The steps of a group are a list named by get_pipeline_steps(); each step is a list of
# the step function (fun) and of a function that builds its arguments from the inputs of the
# pipeline (args), or NULL, which passes the object of the previous step on.

# the steps set for a group in this session (.with_pipeline_steps()), over the built-in steps
.pipeline_steps_set <- new.env(parent = emptyenv())

.builtin_pipeline_steps <- function() {
  create <- list(
    fun = create_SE_step,
    args = function(ctx) {
      list(inl = ctx[["inl"]], exp = ctx[["experiment"]], data_type = ctx[["data_type"]],
           readout = ctx[["readout"]], nested_identifiers = ctx[["nested_identifiers"]],
           override_untrt_controls = ctx[["override_untrt_controls"]],
           import_info = ctx[["import_info"]], units = ctx[["units"]],
           input_identifiers = ctx[["input_identifiers"]])
    }
  )
  normalize <- list(
    fun = normalize_SE,
    args = function(ctx) {
      list(se = ctx[["se"]], data_type = ctx[["data_type"]],
           nested_identifiers = ctx[["nested_identifiers"]],
           nested_confounders = ctx[["inl"]]$nested_confounders,
           control_mean_fxn = ctx[["control_mean_fxn"]], control_assay = ctx[["control_assay"]],
           raw_treated_assay = ctx[["raw_treated_assay"]],
           normalized_assay = ctx[["normalized_assay"]], ndigit_rounding = ctx[["ndigit_rounding"]],
           periods = ctx[["periods"]])
    }
  )
  average <- list(
    fun = average_SE,
    args = function(ctx) {
      list(se = ctx[["se"]], data_type = ctx[["data_type"]],
           series_identifiers = ctx[["nested_identifiers"]],
           normalized_assay = ctx[["normalized_assay"]], averaged_assay = ctx[["averaged_assay"]])
    }
  )
  fit <- list(
    fun = fit_SE,
    args = function(ctx) {
      list(se = ctx[["se"]], data_type = ctx[["data_type"]], averaged_assay = ctx[["averaged_assay"]],
           metrics_assay = ctx[["metrics_assay"]], n_point_cutoff = ctx[["n_point_cutoff"]],
           range_conc = ctx[["range_conc"]], force_fit = ctx[["force_fit"]], pcutoff = ctx[["pcutoff"]],
           cap = ctx[["cap"]], curve_type = ctx[["curve_type"]], fit_fn = ctx[["fit_fn"]],
           fit_args = ctx[["fit_args"]])
    }
  )
  # the single-agent fits of a combination take only the settings of the gDR Hill fit
  fit_combination <- list(
    fun = fit_SE.combinations,
    args = function(ctx) {
      fit_args <- ctx[["fit_args"]]
      list(se = ctx[["se"]], data_type = ctx[["data_type"]],
           series_identifiers = ctx[["nested_identifiers"]], averaged_assay = ctx[["averaged_assay"]],
           fit_args = fit_args[names(fit_args) %in% names(formals(gDRutils::fit_drug_response_metrics))])
    }
  )
  # the time-course path inside the steps is chosen by the group too (.in_time_course_group())
  steps <- list(create_SE = create, normalize_SE = normalize, average_SE = average, fit_SE = fit)
  groups <- list(steps, utils::modifyList(steps, list(fit_SE = fit_combination)), steps)
  names(groups) <- vapply(c("sa", "combo", "time-course"),
                          function(key) data_model(gDRutils::get_supported_experiments(key)),
                          character(1), USE.NAMES = FALSE)
  groups
}

# The steps for an experiment type, from the group of its record. A group without steps (a type
# registered in a group of its own) is an error: the pipeline does not guess which steps fit.
.pipeline_steps_of <- function(data_type) {
  group <- data_model(data_type)
  steps <- if (exists(group, envir = .pipeline_steps_set, inherits = FALSE)) {
    get(group, envir = .pipeline_steps_set, inherits = FALSE)
  } else {
    .builtin_pipeline_steps()[[group]]
  }
  if (is.null(steps)) {
    stop(sprintf("no pipeline steps for the group '%s' of the experiment type '%s'", group, data_type),
         call. = FALSE)
  }
  steps
}

# Runs code with the steps of a group set (NULL restores the built-in steps), for a type in a group
# of its own; the previous steps come back afterwards.
.with_pipeline_steps <- function(group, steps, code) {
  checkmate::assert_string(group)
  if (!is.null(steps)) {
    checkmate::assert_list(steps)
    checkmate::assert_set_equal(names(steps), get_pipeline_steps())
    checkmate::assert_list(steps[["create_SE"]])
    for (step in Filter(Negate(is.null), steps)) {
      checkmate::assert_function(step[["fun"]])
      checkmate::assert_function(step[["args"]])
    }
  }
  old <- if (exists(group, envir = .pipeline_steps_set, inherits = FALSE)) {
    get(group, envir = .pipeline_steps_set, inherits = FALSE)
  }
  .set_pipeline_steps(group, steps)
  on.exit(.set_pipeline_steps(group, old), add = TRUE)
  force(code)
}

.set_pipeline_steps <- function(group, steps) {
  if (is.null(steps)) {
    if (exists(group, envir = .pipeline_steps_set, inherits = FALSE)) {
      rm(list = group, envir = .pipeline_steps_set)
    }
  } else {
    assign(group, steps, envir = .pipeline_steps_set)
  }
  invisible(NULL)
}

# TRUE when an experiment type is in the group of the time-course type, so that a registered type of
# that group takes the time-course path of the steps; FALSE for a name that is not a registered type
.in_time_course_group <- function(data_type) {
  checkmate::assert_string(data_type)
  data_type %in% gDRutils::get_supported_experiments() &&
    identical(data_model(data_type), data_model(gDRutils::get_supported_experiments("time-course")))
}
