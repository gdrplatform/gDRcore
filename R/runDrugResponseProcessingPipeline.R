#' Run drug response processing pipeline
#'
#' Run different components of the gDR drug response processing pipeline.
#' Either: create a SummarizedExperiment and normalize raw treated and control
#' data (create_and_normalize_SE), average data (average_SE), or fit the
#' processed data (fit_SE). See details for more in-depth explanations.
#'
#' @param x data.table of MAE with drug response data
#' @param df_ data.table of raw drug response data containing both treated and
#' untreated values. If a column called \code{"BackgroundValue"} exists
#' in \code{df_}, it will be removed from the \code{readout} column.
#'
#' @param data_type single-agent vs combination
#' @param se \code{SummarizedExperiment} object.
#' @param readout string of the name containing the cell viability readout
#' values.
#' @param control_mean_fxn function indicating how to average controls.
#' Defaults to \code{mean(x, trim = 0.25)}.
#' @param nested_identifiers_l list with the nested_identifiers(character v
#' ectors) for `single-agent` and (optionally) for `combination` data
#' @param nested_identifiers character vector with the nested_identifiers
#' for the given SE with a given data_type
#' @param nested_confounders Character vector of the nested_confounders for a
#' given assay. nested_keys is character vector of column names to include in
#' the data.tables in the assays of the resulting \code{SummarizedExperiment}
#' object. Defaults to the \code{nested_identifiers} and
#' \code{nested_confounders} if passed through \code{create_and_normalize_SE}
#' or \code{runDrugResponseProcessingPipeline}.
#' @param series_identifiers character vector of identifiers in
#' \code{measured} or \code{metric} which define a unique data point. For
#' time-course data the window (\code{period}) is always added.
#' @param import_info list or \code{NULL}; record of the input files that
#' gDRimport attaches to the loaded data (see
#' \code{\link[gDRimport]{get_import_provenance}}). It is stored under
#' \code{provenance$steps$import}. Its element \code{units}, when it has one, holds the
#' concentration unit of each drug (see \code{\link{set_import_units}}); \code{create_SE()}
#' stores it with \code{gDRutils::set_drug_units()} on each experiment, and a drug without an
#' entry is stored as uM, assumed.
#' @param units \code{NULL} or the table of the units of the drugs, as the element \code{units}
#' of \code{import_info} (the default). Without units \code{create_SE()} stores no unit record.
#' @param input_identifiers named character vector or \code{NULL}; the
#' user's names of the identifier columns of \code{x}, mapped to the gDR
#' identifiers they hold, e.g. \code{c(Compound = "drug_name")}. The columns
#' are renamed to the default gDR names with \code{apply_input_identifiers()}
#' and the mapping is stored in \code{metadata(se)$input_identifiers}. The
#' columns named in \code{nested_identifiers_l}, \code{nested_confounders} and
#' \code{override_untrt_controls} can be given under the user's names too. For
#' \code{create_SE()} it defaults to the mapping that
#' \code{apply_input_identifiers()} attached to \code{df_}.
#' @param override_untrt_controls named list containing defining factors in
#' the treatments. Defaults to \code{NULL}.
#' @param ndigit_rounding integer indicating number of digits to round to
#' in calculations. Defaults to \code{4}.
#' @param n_point_cutoff integer of how many points should be considered the
#' minimum required to try to fit a curve. Defaults to \code{4}.
#' @param control_assay string containing the name of the assay representing
#' the controls in the \code{se}. Defaults to \code{"Controls"}.
#' @param raw_treated_assay string containing the name of the assay
#' representing the raw treated data in the \code{se}.
#' Defaults to \code{"RawTreated"}.
#' @param normalized_assay string of the assay name containing the
#' normalized data. Defaults to \code{"Normalized"}.
#' @param averaged_assay string of the name of the averaged assay in the
#' \linkS4class{SummarizedExperiment}. Defaults to \code{"Averaged"}.
#' @param metrics_assay string of the name of the metrics assay to output
#' in the returned \linkS4class{SummarizedExperiment}
#' Defaults to \code{"Metrics"}.
#' @param split_data boolean indicating whether data provided as the
#' MultiAssayExperiment should be split again into appropriate data types
#' @param range_conc vector of concetrations range values.
#' @param force_fit boolean indicating whether or not to force the fit.
#' @param pcutoff numeric cutoff value.
#' @param cap numeric value representing the value to cap the highest allowed
#' relative viability at.
#' @param curve_type vector of curve type values.
#' @param fit_fn function fitting each single-agent curve, called by
#' \code{gDRutils::apply_fit()}. Defaults to \code{gDRutils::fit_drug_response_metrics},
#' the gDR Hill fit. A replacement must return the Metrics columns
#' (\code{gDRutils::get_header("response_metrics")}). The pipeline records the fits of a
#' replacement as its own, under \code{fit_source = "gDR"}. \code{fit_SE.timecourse()}, which adds
#' fits to an existing object, records a custom \code{fit_fn} as \code{"custom"} instead.
#' @param fit_args named list of further arguments for the fits, e.g.
#' \code{list(solver = my_solver)} to fit the Hill curve with another optimiser (see
#' \code{gDRutils::get_solvers()}). Passed to \code{fit_fn} for single-agent data, and
#' to \code{gDRutils::fit_drug_response_metrics()} for the single-agent fits of a
#' combination. For single-agent data, an entry named \code{n_point_cutoff},
#' \code{range_conc}, \code{force_fit}, \code{pcutoff} or \code{cap} replaces the argument
#' of that name and is the value recorded in \code{metadata(se)$fit_parameters}; the
#' record lists the values handed to \code{fit_fn}. \code{range_conc}, \code{force_fit},
#' \code{pcutoff}, \code{cap}, \code{curve_type} and \code{fit_fn} apply to single-agent data
#' only; the fits of a combination take their settings from \code{fit_args} alone.
#' @param data_dir string with the path to the directory with intermediate data
#' of experiments (qs2 files). If set to NULL (default) intermediate data is not
#' saved/read in.
#' @param partial_run logical flag indicating if the pipeline should be run
#' partially (from the step defined with `start_from`)
#' @param start_from string indicating the pipeline step from which partial
#' run should be launched
#' @param selected_experiments character vector with experiments for which
#' pipeline should be run. This option works only for the pipeline being run
#' partially (i.e. with `partial_run` flag set to `TRUE`)
#' @param periods \code{NULL} or a named list of time windows for time-course data,
#' each \code{c(start, end)} in the unit of the duration, half-open: a frame at
#' the start belongs to the window, one at the end to the next. The RV and the GR
#' of the time-course data are computed for these windows. \code{NULL} (default)
#' is one window named \code{"all"} that covers the whole series. It is recorded
#' in the settings of the normalize step and ignored for other data types.
#'
#' @details
#' \code{runDrugResponseProcessingPipeline} is made up of 3 separate steps:
#' \itemize{
#'  \item{"create_and_normalize_SE"}
#'  \item{"average_SE"}
#'  \item{"fit_SE"}
#'}
#'
#' For create_and_normalize_SE, this creates a SummarizedExperiment object
#' from a data.table, where the data.table contains treatments on rows, and
#' conditions on columns.
#' A \linkS4class{SummarizedExperiment} object containing two asssays is
#' created: treated readouts will live in an assay called \code{"RawTreated"},
#' and reference readouts live in an assay called \code{"Controls"}.
#' Subsequently, the treated and control elements will be normalized to output
#' two metrics:
#'
#' For average_SE, take the normalized assay and average the nested
#' \code{DataFrame}s across unique\code{nested_identifiers}.
#'
#' For fit_SE, take the averaged assay and fit curves to obtain metrics, one
#' set of metrics for each normalization type set.
#'
#' Each step records its settings in \code{metadata(se)$provenance}: create_SE
#' under \code{steps$create} (including the number of masked wells it dropped),
#' normalize_SE under \code{steps$normalize} (including how GR was computed for
#' each drug x cell line pair), average_SE under \code{steps$average}, and the
#' fit under \code{fits} (see \code{\link[gDRutils]{get_SE_provenance}}).
#' Steps read back from intermediate files in a partial run keep what they
#' recorded when they were written.
#'
#' Pipeline can be run partially with `partial_run` flag set to TRUE. The
#' `start_from` string defines the step from which the pipeline will be
#' launched. However, partial run of the pipeline is possible only if the whole
#' pipeline was launched at least once with defined `data_dir` and intermediate
#' data was saved as qs2 files into `data_dir`.
#'
#' Time-course data is recognized by repeated readings of the same well on a
#' plate that also has a reading at exactly time zero and at least three time
#' points; a plate read repeatedly without a reading at time zero is processed
#' as end-point data, with a warning. Time-course data
#' goes through the same steps as the other types, for the windows given in
#' \code{periods}. Next to the \code{"LogFoldChange"} assay it gets the vehicle wells
#' in \code{"Controls"} and, as normalization types RV and GR, the values of every
#' window (\code{period}) in \code{"Normalized"}, \code{"Averaged"} and
#' \code{"Metrics"}; the duration stays the time key of \code{"RawTreated"},
#' \code{"Controls"} and \code{"LogFoldChange"}. No value of a single frame is
#' stored. Per well, the RV of a window is the mean over the frames of the window
#' of the readout over the trimmed mean of the vehicle readouts of the same plate,
#' cell line and frame; frames without a vehicle reading are left out of the mean,
#' with a warning. The GR of a window is \code{2^(slope / control slope) - 1}: the
#' slope of the \code{LogFoldChange} over the duration, in doublings per day, over all
#' the frames of the window, and the mean slope of the vehicle wells of the same
#' plate, cell line and window as control; it is \code{NA}, with a warning, for a
#' well with fewer than two frames in the window or without a positive control
#' slope. The values of replicate wells are averaged by \code{average_SE()}. The fit
#' makes one curve for each normalization type and window; in a combination arm, a
#' row of its own, the upper asymptote is the response of the row of the partner
#' alone (same cell line, normalization type and window), and a row without a
#' concentration above zero has no Metrics. \code{normalize_SE()} upgrades a stored
#' time-course SE made by gDRcore 1.11.10 or later. An SE made before, which holds
#' the duration in \code{rowData} instead of in the nested data, is refused with an
#' error of class \code{"gDRcore_legacy_time_course_layout"}: rebuild it with
#' \code{create_SE()} from its raw data. The older growth-rate analysis of
#' \code{\link{fit_SE.timecourse}} is not changed.
#'
#' Pipeline can be run for the selected experiments by changing the default
#' value of `selected_experiments` param. This scenario only works when
#' `partial_run` is enabled.
#'
#' @name runDrugResponseProcessingPipelineFxns
#' @keywords runDrugResponseProcessingPipeline
#'
#' @examples
#' p_dir <- file.path(tempdir(), "pcheck")
#' dir.create(p_dir)
#' td <- gDRimport::get_test_data()
#' l_tbl <- gDRimport::load_data(
#'   manifest_file = gDRimport::manifest_path(td),
#'   df_template_files = gDRimport::template_path(td),
#'   results_file = gDRimport::result_path(td)
#' )
#' imported_data <- merge_data(
#'   l_tbl$manifest,
#'   l_tbl$treatments,
#'   l_tbl$data
#' )
#' runDrugResponseProcessingPipeline(
#'   imported_data,
#'   data_dir = p_dir
#' )
#'
#' @return MAE object
#'
NULL


#' @rdname runDrugResponseProcessingPipelineFxns
#' @export
create_and_normalize_SE <- function(df_,
                                    data_type,
                                    readout = "ReadoutValue",
                                    control_mean_fxn = function(x) {
                                      mean(x, trim = 0.25)
                                    },
                                    nested_identifiers = NULL,
                                    nested_confounders = intersect(
                                      names(df_),
                                      gDRutils::get_env_identifiers("barcode")
                                    ),
                                    override_untrt_controls = NULL,
                                    ndigit_rounding = 4,
                                    control_assay = "Controls",
                                    raw_treated_assay = "RawTreated",
                                    normalized_assay = "Normalized") {

  checkmate::assert_data_table(df_)
  checkmate::assert_string(data_type)
  checkmate::assert_string(readout)
  checkmate::assert_function(control_mean_fxn)
  checkmate::assert_character(nested_identifiers, null.ok = TRUE)
  checkmate::assert_character(nested_confounders, null.ok = TRUE)
  checkmate::assert_vector(override_untrt_controls, null.ok = TRUE)
  checkmate::assert_numeric(ndigit_rounding)
  checkmate::assert_string(control_assay)
  checkmate::assert_string(raw_treated_assay)
  checkmate::assert_string(normalized_assay)

  se <- create_SE(df_ = df_,
    data_type = data_type,
    readout = readout,
    nested_identifiers = nested_identifiers,
    nested_confounders = nested_confounders,
    override_untrt_controls = override_untrt_controls)
  se <- normalize_SE(se = se,
    data_type = data_type,
    nested_identifiers = nested_identifiers,
    nested_confounders = nested_confounders,
    control_mean_fxn = control_mean_fxn,
    control_assay = control_assay,
    raw_treated_assay = raw_treated_assay,
    normalized_assay = normalized_assay,
    ndigit_rounding = ndigit_rounding)
  se
}


#' @rdname runDrugResponseProcessingPipelineFxns
#' @export
runDrugResponseProcessingPipeline <- function(x,
                                              readout = "ReadoutValue",
                                              control_mean_fxn = function(x) {
                                                mean(x, trim = 0.25)
                                              },
                                              nested_identifiers_l = NULL,
                                              nested_confounders =
                                                gDRutils::get_env_identifiers(
                                                  "barcode"
                                                ),
                                              override_untrt_controls = NULL,
                                              ndigit_rounding = 4,
                                              n_point_cutoff = 4,
                                              control_assay = "Controls",
                                              raw_treated_assay = "RawTreated",
                                              normalized_assay = "Normalized",
                                              averaged_assay = "Averaged",
                                              metrics_assay = "Metrics",
                                              split_data = TRUE,
                                              data_dir = NULL,
                                              partial_run = FALSE,
                                              start_from =
                                                get_pipeline_steps()[1],
                                              selected_experiments = NULL,
                                              range_conc = c(5e-3, 5),
                                              force_fit = FALSE,
                                              pcutoff = 0.05,
                                              cap = 0.1,
                                              curve_type = c("GR", "RV"),
                                              fit_fn = gDRutils::fit_drug_response_metrics,
                                              fit_args = list(),
                                              periods = NULL,
                                              input_identifiers = NULL) {

  if (!is.null(input_identifiers)) {
    if (!data.table::is.data.table(x)) {
      stop("'input_identifiers' is only supported for a data.table input")
    }
    x <- apply_input_identifiers(x, input_identifiers)
    # the other arguments may name the columns as the user does
    if (!missing(nested_confounders)) {
      nested_confounders <- .translate_input_columns(nested_confounders, input_identifiers)
    }
    if (!is.null(nested_identifiers_l)) {
      nested_identifiers_l <- lapply(nested_identifiers_l, .translate_input_columns, input_identifiers)
    }
    if (!is.null(override_untrt_controls)) {
      names(override_untrt_controls) <- .translate_input_columns(names(override_untrt_controls), input_identifiers)
    }
  }

  checkmate::assert_multi_class(x, c("data.table", "MultiAssayExperiment"))
  if (data.table::is.data.table(x)) {
    checkmate::assert_true(any(
      gDRutils::get_env_identifiers("untreated_tag") %in%
        x[[gDRutils::get_env_identifiers("drug")]]
    ))
  }
  checkmate::assert_string(readout)
  checkmate::assert_function(control_mean_fxn)
  checkmate::assert_multi_class(nested_identifiers_l, c("list"), null.ok = TRUE)
  checkmate::assert_character(nested_confounders, null.ok = TRUE)
  checkmate::assert_vector(override_untrt_controls, null.ok = TRUE)
  checkmate::assert_numeric(ndigit_rounding)
  checkmate::assert_number(n_point_cutoff)
  checkmate::assert_string(control_assay)
  checkmate::assert_string(raw_treated_assay)
  checkmate::assert_string(normalized_assay)
  checkmate::assert_string(averaged_assay)
  checkmate::assert_string(metrics_assay)
  if (!is.null(data_dir)) {
    checkmate::assert_directory(data_dir)
  }
  checkmate::assert_flag(partial_run)
  checkmate::assert_string(start_from)
  checkmate::assert_choice(start_from, get_pipeline_steps())
  checkmate::assert_character(selected_experiments, null.ok = TRUE)
  checkmate::assert_subset(selected_experiments,
                           gDRutils::get_supported_experiments())
  if (!is.null(periods)) {
    .assert_time_course_periods(periods)
  }

  if (!is.null(selected_experiments) && !partial_run) {
    stop("Selected experiments are only supported with partial_run enabled")
  }

  if (is.null(data_dir) && partial_run) {
    stop(
      "Path for/to the intermediate data is required with partial_run enabled"
    )
  }

  # an MAE processed before may carry custom identifiers; its columns are renamed
  # to the default identifiers, which is what the session holds from here on
  if (inherits(x, "MultiAssayExperiment")) {
    # an MAE processed before keeps the import step it recorded then
    import_info <- lapply(names(x), function(e) {
      gDRutils::get_SE_provenance(x[[e]])$steps$import$settings
    })
    names(import_info) <- names(x)
    # The units an experiment records are kept, as are those of the import it recorded. The
    # unit belongs to a drug, not to an experiment, and the data is split into experiments again,
    # so an experiment of the result need not be one of the input: one table of the units of all
    # the experiments goes to every experiment, which keeps the drugs that it has.
    units_l <- lapply(names(x), function(e) {
      units <- .units_of_se(x[[e]])
      if (is.null(units)) import_info[[e]][["units"]] else units
    })
    units_mae <- .merge_stored_units(units_l)
    # and the user's names of its identifier columns; the data is split into experiments again,
    # so every experiment gets the mapping of all of them
    input_identifiers <- .merge_input_identifiers(
      lapply(names(x), function(e) S4Vectors::metadata(x[[e]])$input_identifiers)
    )
    x <- gDRutils::standardize_mae(x, use_default = TRUE)
  } else {
    import_info <- attr(x, "gDR_import", exact = TRUE)
    # one warning for the drugs whose unit was assumed, unless the import has given it
    if (!isTRUE(import_info[["units_warned"]])) {
      .signal_units_assumed(import_info[["units"]])
    }
    input_identifiers <- attr(x, "gDR_input_identifiers", exact = TRUE)
  }

  inl <- prepare_input(x,
                       nested_confounders,
                       nested_identifiers_l,
                       split_data = split_data)
  # sel - list with all experiments data
  # se - list with single experiment data
  se <- list()
  sel <- list()

  for (experiment in names(inl$df_list)) {

    # skip pipeline for not selected experiments (optionally)
    # in detail: read intermediate data from the last step
    if (!is.null(selected_experiments) &&
        !(experiment %in% selected_experiments) &&
        partial_run) {

      message("Reading intermediate data for ", experiment)
      sel[[experiment]] <- read_intermediate_data(
        path = data_dir,
        step = tail(get_pipeline_steps(), n = 1),
        experiment = experiment
      )

    } else {

      message("Processing ", experiment)
      data_type <- experiment
      nested_identifiers <- inl$nested_identifiers_l[[data_model(data_type)]]

      run_vars <- list(
        partial_run = partial_run,
        start_from = start_from,
        exp = experiment,
        data_dir = data_dir
      )

      # 1st step - Create SE
      se <- run_pipeline_step(
        run_vars = run_vars,
        step = "create_SE",
        se = se,
        step_fun = create_SE_step,
        step_args = list(
          inl = inl,
          exp = experiment,
          data_type = data_type,
          readout = readout,
          nested_identifiers = nested_identifiers,
          override_untrt_controls = override_untrt_controls,
          import_info = if (inherits(x, "MultiAssayExperiment")) import_info[[experiment]] else import_info,
          units = if (inherits(x, "MultiAssayExperiment")) units_mae else import_info[["units"]],
          input_identifiers = input_identifiers
          ),
        if_paste_warnings = TRUE
      )

      # 2nd step - Normalize SE
      se <- run_pipeline_step(
        run_vars = run_vars,
        step = "normalize_SE",
        se = se,
        step_fun = normalize_SE,
        step_args = list(
          se = se$result,
          data_type = data_type,
          nested_identifiers = nested_identifiers,
          nested_confounders = inl$nested_confounders,
          control_mean_fxn = control_mean_fxn,
          control_assay = control_assay,
          raw_treated_assay = raw_treated_assay,
          normalized_assay = normalized_assay,
          ndigit_rounding = ndigit_rounding,
          periods = periods
        ),
        if_paste_warnings = TRUE
      )

      # 3rd step - Average SE
      se <- run_pipeline_step(
        run_vars = run_vars,
        step = "average_SE",
        se = se,
        step_fun = average_SE,
        step_args = list(
          se = se$result,
          data_type = data_type,
          series_identifiers = nested_identifiers,
          normalized_assay = normalized_assay,
          averaged_assay = averaged_assay
        ),
        if_paste_warnings = TRUE
      )

      # 4th step - Fit SE
      if (data_type == gDRutils::get_supported_experiments("combo")) {
        step_args <- list(
          se = se$result,
          data_type = data_type,
          series_identifiers = nested_identifiers,
          averaged_assay = averaged_assay,
          fit_args = fit_args[names(fit_args) %in%
                                names(formals(gDRutils::fit_drug_response_metrics))]
        )
        step_fun <- fit_SE.combinations
      } else {
        step_args <- list(
          se = se$result,
          data_type = data_type,
          averaged_assay = averaged_assay,
          metrics_assay = metrics_assay,
          n_point_cutoff = n_point_cutoff,
          range_conc = range_conc,
          force_fit = force_fit,
          pcutoff = pcutoff,
          cap = cap,
          curve_type = curve_type,
          fit_fn = fit_fn,
          fit_args = fit_args
        )
        step_fun <- fit_SE
      }
      se <- run_pipeline_step(
        run_vars = run_vars,
        step = "fit_SE",
        se = se,
        step_fun = step_fun,
        step_args = step_args,
        if_read_intermediate_data = FALSE
      )

      paste_warnings(se$warnings)
      sel[[experiment]] <- se$result
      se <- list()
    }
   }

  gDRutils::reset_env_identifiers()
  MultiAssayExperiment::MultiAssayExperiment(experiments = sel)
}
