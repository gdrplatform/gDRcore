#' @rdname runDrugResponseProcessingPipelineFxns
#' @export
#'
fit_SE <- function(se,
                   data_type = "single-agent",
                   nested_identifiers = NULL,
                   averaged_assay = "Averaged",
                   metrics_assay = "Metrics",
                   n_point_cutoff = 4,
                   range_conc = c(5e-3, 5),
                   force_fit = FALSE,
                   pcutoff = 0.05,
                   cap = 0.1,
                   curve_type = NULL,
                   fit_fn = gDRutils::fit_drug_response_metrics,
                   fit_args = list()) {

  # Assertions:
  checkmate::assert_class(se, "SummarizedExperiment")
  checkmate::assert_string(data_type)
  checkmate::assert_choice(data_type, choices = gDRutils::get_supported_experiments())
  # the fit of a type follows its group: single-agent (with the legacy co-dilution, which only old
  # objects have) or time-course; a combination is fitted by fit_SE.combinations()
  is_time_course <- .in_time_course_group(data_type)
  checkmate::assert_choice(
    data_model(data_type),
    choices = vapply(c("sa", "time-course"), function(key) data_model(gDRutils::get_supported_experiments(key)),
                     character(1), USE.NAMES = FALSE),
    .var.name = "group of data_type"
  )
  checkmate::assert_character(nested_identifiers, null.ok = TRUE)
  checkmate::assert_string(averaged_assay)
  checkmate::assert_string(metrics_assay)
  checkmate::assert_number(n_point_cutoff)
  checkmate::assert_numeric(range_conc)
  checkmate::assert_logical(force_fit)
  checkmate::assert_number(pcutoff)
  checkmate::assert_number(cap)
  # NULL fits the normalizations that the record of data_type declares. apply_fit() then takes
  # them from the fit profile and reports the rows whose normalization the profile does not
  # declare; an explicit curve_type picks a subset on purpose.
  declared_curve_types <- is.null(curve_type)
  curve_type <- .resolve_normalizations(curve_type, data_type, "curve_type")
  gDRutils::validate_se_assay_name(se, averaged_assay)

  if (is.null(nested_identifiers)) {
    nested_identifiers <- get_default_nested_identifiers(
      se,
      data_model(data_type)
    )
  }

  checkmate::assert_function(fit_fn)
  checkmate::assert_list(fit_args, names = "unique")

  # Pass the settings through fit_args rather than a closure, so the recipe that
  # apply_fit() records names the fit function and its arguments. The built-in settings
  # go only to a fit_fn that takes them; the caller's fit_args (e.g. a solver) override
  # them and are always passed.
  default_args <- list(
    capping_fold = 5,
    range_conc = range_conc,
    pcutoff = pcutoff,
    n_point_cutoff = n_point_cutoff,
    force_fit = force_fit,
    cap = cap
  )
  fn_formals <- names(formals(fit_fn))
  if (!"..." %in% fn_formals) {
    default_args <- default_args[names(default_args) %in% fn_formals]
  }
  fit_args <- utils::modifyList(default_args, fit_args)

  # slicing_cols: use nested_identifiers only when they extend beyond the default
  # "normalization_type" (e.g. co-dilution adds "ratio"). For standard SA data
  # the profile default ("normalization_type") is used.
  default_nested <- get_default_nested_identifiers(se, data_model(data_type))
  if (identical(nested_identifiers, default_nested)) {
    slicing_cols <- NULL  # let apply_fit use the profile default (normalization_type)
  } else {
    slicing_cols <- nested_identifiers
  }

  # slicing_values = curve_type filters to only the requested normalization types.
  se <- if (is_time_course) {
    # the profile fit, then the arms of the combinations (see .fit_time_course())
    .fit_time_course(se, fit_fn, fit_args, averaged_assay, metrics_assay, curve_type)
  } else {
    gDRutils::apply_fit(
      se = se,
      fit_fn = fit_fn,
      # the first fit profile of the record: the profile of the same name for a built-in type
      data_type = gDRutils::get_experiment_type(data_type)[["fit_profiles"]][[1]],
      slicing_cols = slicing_cols,
      slicing_values = if (declared_curve_types) NULL else curve_type,
      input_assay = averaged_assay,
      output_assay = metrics_assay,
      merge = "replace",
      on_error = "warn",
      fit_source = "gDR",
      fit_args = fit_args,
      native = TRUE
    )
  }

  # Plots, the report and the combination stages read the Metrics columns by name, so a
  # replacement fit function has to produce them; stop here rather than downstream.
  if (!identical(fit_fn, gDRutils::fit_drug_response_metrics) &&
      metrics_assay %in% SummarizedExperiment::assayNames(se)) {
    fitted <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se, metrics_assay))
    required <- gDRutils::get_header("response_metrics")
    required <- required[!endsWith(required, "_sd")]  # added by replicate averaging, not by a fit
    missing <- setdiff(required, names(fitted))
    if (NROW(fitted) > 0L && length(missing) > 0L) {
      stop(sprintf(
        paste("fit_fn must return the Metrics columns; missing: %s.",
              "To store another model's own parameters, use gDRutils::apply_fit()",
              "with its own output_assay."),
        toString(missing)
      ))
    }
  }

  # Ensure the Metrics assay always exists after fitting, even when apply_fit
  # returns the original SE without it (all-empty results scenario where
  # apply_bumpy_function errors on dimnames mismatch).
  if (!metrics_assay %in% SummarizedExperiment::assayNames(se)) {
    # Build an empty BumpyDataFrameMatrix with the full Metrics column schema
    # so that validate_SE() can verify normalization_type and fit_source are
    # present even when no fits succeeded.
    nr <- NROW(se)
    nc <- NCOL(se)
    metric_cols <- c(gDRutils::get_header("response_metrics"), "normalization_type", "fit_source")
    empty_df <- S4Vectors::DataFrame(
      matrix(character(0), nrow = 0, ncol = length(metric_cols)),
      check.names = FALSE
    )
    names(empty_df) <- metric_cols
    empty_bm <- BumpyMatrix::splitAsBumpyMatrix(
      empty_df,
      row = rep(seq_len(nr), nc),
      column = rep(seq_len(nc), each = nr)
    )
    dimnames(empty_bm) <- dimnames(se)
    SummarizedExperiment::assay(se, metrics_assay, withDimnames = FALSE) <- empty_bm
  }

  fit_parameters <- .used_fit_parameters(
    fit_fn, fit_args, c("n_point_cutoff", "range_conc", "force_fit", "pcutoff", "cap")
  )
  se <- gDRutils::set_SE_fit_parameters(se, value = fit_parameters)
  # the versions that produced the fit, as in the provenance run block; the whole
  # sessionInfo() also listed every package loaded at that moment, so two fits of
  # the same data gave different objects. Other entries of .internal belong to other
  # code (e.g. the record a data store keeps of a pulled dataset) and are kept; session_info
  # is the field that versions replaced.
  internal <- gDRutils::get_SE_processing_metadata(se)
  if (!is.list(internal)) internal <- list()
  internal$session_info <- NULL
  internal$date_processed <- Sys.Date()
  internal$versions <- list(
    R = paste(R.version$major, R.version$minor, sep = "."),
    gDRcore = as.character(utils::packageVersion("gDRcore")),
    gDRutils = as.character(utils::packageVersion("gDRutils"))
  )
  se <- gDRutils::set_SE_processing_metadata(se, value = internal)

  se
}


# The settings that the fit used: the values in fit_args, which fit_SE() hands to fit_fn,
# and for a setting that fit_args sets to NULL (modifyList() drops it) the default of the
# formal of fit_fn. A setting that fit_fn does not take is left out.
#' @keywords internal
.used_fit_parameters <- function(fit_fn, fit_args, keys) {
  out <- fit_args[intersect(keys, names(fit_args))]
  fn_formals <- formals(fit_fn)
  for (k in setdiff(intersect(keys, names(fn_formals)), names(out))) {
    if (identical(fn_formals[[k]], quote(expr = ))) next
    value <- tryCatch(eval(fn_formals[[k]], environment(fit_fn)), error = function(e) NULL)
    if (!is.null(value)) out[[k]] <- value
  }
  out[intersect(keys, names(out))]
}
