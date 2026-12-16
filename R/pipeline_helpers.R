#' @keywords pipeline
#' @keywords internal
create_SE_step <- function(inl,
                           exp,
                           data_type,
                           readout,
                           control_mean_fxn,
                           nested_identifiers,
                           override_untrt_controls,
                           import_info = NULL,
                           units = import_info[["units"]],
                           input_identifiers = NULL) {
  df <- inl$df_list[[exp]]
  if (is.null(df)) {

    msg1 <- sprintf(
      "It's impossible to run pipeline from the first
      step ('%s') for experiment: '%s'. ",
      get_pipeline_steps()[1], exp
    )
    msg2 <- sprintf(
      "Consider running the pipeline from the second ('%s') step",
      get_pipeline_steps()[2]
    )
    stop(c(msg1, msg2))

  }

  se <- create_SE(
    df_ = df,
    data_type = data_type,
    readout = readout,
    nested_identifiers = nested_identifiers,
    nested_confounders = inl$nested_confounders,
    override_untrt_controls = override_untrt_controls,
    import_info = import_info,
    units = units,
    input_identifiers = input_identifiers
  )
  invisible(se)
}

#' @keywords pipeline
#' @keywords internal
run_pipeline_step <- function(run_vars,
                              step,
                              se,
                              step_fun,
                              step_args,
                              if_paste_warnings = FALSE,
                              if_read_intermediate_data = TRUE) {
  if (!run_vars$partial_run || !do_skip_step(step, run_vars$start_from)) {
    se <- purrr::quietly(do.call)(step_fun, step_args)
    # Pass on WARN/ERROR/FATAL log lines from the step as messages, whether the appender printed
    # them (se$output) or signalled them (se$messages); INFO and below stay out.
    for (msg in .drop_log_messages(se$messages)) {
      message(msg, appendLF = FALSE)
    }
    for (line in .get_log_lines(se$output)) {
      message(line)
    }

    if (!is.null(run_vars$data_dir)) {
      save_intermediate_data(run_vars$data_dir, step, run_vars$exp, se$result)
    }
    if (if_paste_warnings) {
      paste_warnings(se$warnings)
    }
  } else {
    if (if_read_intermediate_data &&
        is_preceding_step(step, run_vars$start_from)) {
      se$result <- read_intermediate_data(run_vars$data_dir, step, run_vars$exp)
    }
  }

  invisible(se)
}

#' Pick the log lines of the severe levels out of the text a step printed
#'
#' An appender of futile.logger that prints (the default up to version 1.4.3) writes one line per
#' record in the layout \code{LEVEL [time] message}. Only the first line of a record that spans
#' several lines carries the level, so only that line is returned.
#'
#' @param output string with the text a step printed, the \code{output} of
#' \code{purrr::quietly()}.
#' @param levels character vector with the log levels to keep.
#' @return character vector with the matching lines; empty if there are none.
#' @keywords internal
#' @noRd
.get_log_lines <- function(output, levels = c("FATAL", "ERROR", "WARN")) {
  lines <- unlist(strsplit(output, "\n", fixed = TRUE), use.names = FALSE)
  grep(.log_line_pattern(levels), lines, value = TRUE)
}

#' Drop the log records of the low levels from the messages a step signalled
#'
#' An appender of futile.logger that signals messages (the default since version 1.4.9) delivers
#' every record of the step, INFO included, as a message that starts with \code{LEVEL [time]}. A
#' message that is not a log record is kept as it is.
#'
#' @param messages character vector with the messages of a step, the \code{messages} of
#' \code{purrr::quietly()}.
#' @param levels character vector with the log levels to keep.
#' @return character vector with the messages that are not log records and the log records of
#' \code{levels}, in their original order.
#' @keywords internal
#' @noRd
.drop_log_messages <- function(messages, levels = c("FATAL", "ERROR", "WARN")) {
  all_levels <- c("FATAL", "ERROR", "WARN", "INFO", "DEBUG", "TRACE")
  is_record <- grepl(.log_line_pattern(all_levels), messages)
  messages[!is_record | grepl(.log_line_pattern(levels), messages)]
}

# the start of a futile.logger record of one of the levels
.log_line_pattern <- function(levels) {
  sprintf("^(%s) \\[", paste(levels, collapse = "|"))
}

#' get pipeline steps
#'
#' @return vector with steps
#'
#' @keywords internal
get_pipeline_steps <-
  function() {
    c("create_SE",
      "normalize_SE",
      "average_SE",
      "fit_SE")
  }

#' check if the given step can be skipped if partial run is chosen
#'
#' @param current_step, string with the step to be evaluated
#' @param start_from string indicating the pipeline step from which partial
#' run should be launched
#' @param steps charvect with all available steps
#'
#' @keywords internal
#' @return logical
#'
do_skip_step <-
  function(current_step, start_from, steps = get_pipeline_steps()) {

    checkmate::assert_choice(current_step, steps)
    checkmate::assert_choice(start_from, steps, null.ok = TRUE)
    checkmate::assert_character(steps)

    if (is.null(start_from)) {
      FALSE
    } else {
      c_idx <- which(steps %in% current_step)
      s_idx <- which(steps %in% start_from)
      c_idx < s_idx
    }
  }

#' check if the given step is preceding the step chosen in the partial run
#'
#' @param current_step, string with the step to be evaluated
#' @param start_from string indicating the pipeline step from which
#' partial run should be launched
#' @param steps charvect with all available steps
#'
#' @keywords internal
#' @return logical
#'
is_preceding_step <-
  function(current_step, start_from, steps = get_pipeline_steps()) {

    checkmate::assert_choice(current_step, steps)
    checkmate::assert_choice(start_from, steps)
    checkmate::assert_character(steps)

    c_idx <- which(steps %in% current_step)
    s_idx <- which(steps %in% start_from)
    s_idx - c_idx == 1
  }

#' save intermediate data for the given experiment and step to qs2 file
#'
#' @param path string with the save directory for the qs2 file
#' @param step, string with the step name
#' @param experiment string with the experiment name
#' @param se output se
#'
#' @keywords internal
#'
#' @return \code{NULL}
#'
save_intermediate_data <- function(path, step, experiment, se) {

  if (!requireNamespace("qs2", quietly = TRUE)) {
    stop("Package 'qs2' is required for saving intermediate data. Please install it.")
  }
  checkmate::assert_directory(path, "rw")
  checkmate::assert_string(step)
  checkmate::assert_string(experiment)

  fpath <- file.path(path, paste0(experiment, "__", step, ".qs2"))
  qs2::qs_save(se, fpath)
}

#' Read the SummarizedExperiment saved after a pipeline step
#'
#' Run with \code{data_dir}, \code{\link{runDrugResponseProcessingPipeline}} saves the
#' SummarizedExperiment of every experiment after every step as
#' \code{<data_dir>/<experiment>__<step>.qs2}. This reads one of them back.
#'
#' @param path string with the directory passed as \code{data_dir}
#' @param step string with the step name: \code{"create_SE"}, \code{"normalize_SE"},
#' \code{"average_SE"} or \code{"fit_SE"}
#' @param experiment string with the experiment name, e.g. \code{"single-agent"}
#'
#' @examples
#' p_dir <- file.path(tempdir(), "read_step")
#' dir.create(p_dir)
#' td <- gDRimport::get_test_data()
#' l_tbl <- gDRimport::load_data(
#'   manifest_file = gDRimport::manifest_path(td),
#'   df_template_files = gDRimport::template_path(td),
#'   results_file = gDRimport::result_path(td)
#' )
#' imported_data <- merge_data(l_tbl$manifest, l_tbl$treatments, l_tbl$data)
#' mae <- runDrugResponseProcessingPipeline(imported_data, data_dir = p_dir)
#' read_intermediate_data(p_dir, "normalize_SE", "single-agent")
#'
#' @keywords runDrugResponseProcessingPipeline
#' @export
#' @return SummarizedExperiment
#'
read_intermediate_data <- function(path, step, experiment) {

  if (!requireNamespace("qs2", quietly = TRUE)) {
    stop("Package 'qs2' is required to read intermediate data. Please install it.")
  }
  checkmate::assert_directory(path, "r")
  checkmate::assert_choice(step, get_pipeline_steps())
  checkmate::assert_string(experiment)

  fpath <- file.path(path, paste0(experiment, "__", step, ".qs2"))
  checkmate::assert_file_exists(fpath)
  qs2::qs_read(fpath)
}

#' @keywords internal
paste_warnings <- function(list, sep = "\n") {
  if (length(list)) {
    pasted <- paste(list, collapse = sep)
    warning(pasted, call. = FALSE)
  } else {
    invisible(NULL)
  }
}
