#' @rdname runDrugResponseProcessingPipelineFxns
#' @examples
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
#'
#' inl <- prepare_input(imported_data)
#' se <- create_SE(
#'  inl$df_list[["single-agent"]],
#'  data_type = "single-agent",
#'  nested_confounders = inl$nested_confounders)
#'
#' normalize_SE(se, data_type = "single-agent")
#' @export
#'
normalize_SE <- function(se,
                         data_type,
                         nested_identifiers = NULL,
                         nested_confounders =
                           gDRutils::get_SE_identifiers(
                             se,
                             "barcode",
                             simplify = TRUE
                           ),
                         control_mean_fxn = function(x) {
                           mean(x, trim = 0.25)
                         },
                         control_assay = "Controls",
                         raw_treated_assay = "RawTreated",
                         normalized_assay = "Normalized",
                         ndigit_rounding = 4,
                         periods = NULL) {

  # Assertions
  checkmate::assert_class(se, "SummarizedExperiment")
  gDRutils::local_SE_identifiers(se)
  checkmate::assert_character(data_type)
  checkmate::assert_character(nested_identifiers, null.ok = TRUE)
  checkmate::assert_character(nested_confounders, null.ok = TRUE)
  checkmate::assert_function(control_mean_fxn)
  checkmate::assert_string(control_assay)
  checkmate::assert_string(raw_treated_assay)
  checkmate::assert_string(normalized_assay)
  checkmate::assert_number(ndigit_rounding)
  checkmate::assert_list(periods, null.ok = TRUE)

  gDRutils::validate_se_assay_name(se, control_assay)
  gDRutils::validate_se_assay_name(se, raw_treated_assay)

  # the time-course path for the types of the group of time-course, see .in_time_course_group()
  is_time_course <- .in_time_course_group(data_type)

  duration_name <- gDRutils::get_SE_identifiers(
    se,
    "duration",
    simplify = TRUE
  )

  if (is_time_course) {
    # An object made before gDRcore 1.11.10 holds the duration in rowData: stop
    # here, before anything is rebuilt or made.
    .assert_time_course_layout(se, raw_treated_assay)
    # An object made before the vehicle wells were stored has placeholders in
    # its controls: they are rebuilt from the vehicle rows of RawTreated.
    se <- .rebuild_time_course_controls(se, control_assay, raw_treated_assay, nested_confounders)
    # LogFoldChange: the log2 ratio to the reading at time 0 of the same well
    se <- normalize_SE_time_course(se)
    if (!"LogFoldChange" %in% SummarizedExperiment::assayNames(se)) {
      stop("the time-course data have no reading at time 0, the reference of the LogFoldChange")
    }
    lfc_settings <- S4Vectors::metadata(se)[["provenance"]][["steps"]][["normalize"]][["settings"]]
    lfc_dt <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(
      SummarizedExperiment::assay(se, "LogFoldChange", withDimnames = FALSE)
    ))
    # the windows of RV and GR; none given is one window over the whole series
    periods <- .resolve_time_course_periods(periods, lfc_dt[[duration_name]])
    # A control reading belongs to a time: the vehicle is matched on the plate
    # and on the duration of the reading, and the duration is kept in the output.
    nested_confounders <- unique(c(nested_confounders, duration_name))
  }

  if (length(nested_confounders) == 0) {
    nested_confounders <- NULL
  }

  if (is.null(nested_identifiers)) {
    nested_identifiers <- get_default_nested_identifiers(
      se,
      data_model(data_type)
    )
  }
  if (is_time_course) {
    nested_identifiers <- unique(c(nested_identifiers, duration_name))
  }

  # Keys
  nested_keys <- c(nested_identifiers, nested_confounders)
  trt_keys <- gDRutils::get_SE_keys(se, key_type = "Trt")

  cdata <- SummarizedExperiment::colData(se)
  rdata <- SummarizedExperiment::rowData(se)

  rn_cdata <- rownames(cdata)
  rn_rdata <- rownames(rdata)

  cdata <- data.table::as.data.table(cdata)
  rdata <- data.table::as.data.table(rdata)

  cdata[, rn := rn_cdata]
  rdata[, rn := rn_rdata]

  data.table::setkey(cdata, rn)
  data.table::setkey(rdata, rn)

  cl_names <- gDRutils::get_SE_identifiers(
    se,
    "cellline_name",
    simplify = TRUE
  )

  cell_ref_div_col <- gDRutils::get_SE_identifiers(se,
                                                   "cellline_ref_div_time",
                                                   simplify = TRUE
                                                   )
  if (!any(cell_ref_div_col == names(cdata))) {
    cdata[[cell_ref_div_col]] <- NA
  }

  refs <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assays(se)[[control_assay]]
  ))
  data.table::setkey(refs, row, column)

  trt <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assays(se)[[raw_treated_assay]]
  ))
  data.table::setkey(trt, row, column)

  if (any("swap_sa" == names(trt))) {
    conc <- gDRutils::get_env_identifiers("concentration")
    conc2 <- gDRutils::get_env_identifiers("concentration2")
    swap_idx <- !is.na(trt$swap_sa)
    if (any(swap_idx)) {
    trt[swap_idx, c(conc, conc2) := .(get(conc2), get(conc))]
    }
  }

  cols_to_remove <- c("record_id", "swap_sa")
  refs_remove <- intersect(cols_to_remove, names(refs))
  trt_remove <- intersect(cols_to_remove, names(trt))

  if (length(refs_remove)) {
    data.table::set(refs, , refs_remove, NULL)
  }

  if (length(trt_remove)) {
    data.table::set(trt, , trt_remove, NULL)
  }

  # Extract common nested_confounders shared by trt_df and ref_df
  nested_confounders <- Reduce(intersect, list(nested_confounders,
                                               names(trt),
                                               names(refs)))

  # time-course: the RV of every frame, an input of the RV of a window (below); the
  # GR of a window is made from the LogFoldChange
  norm_cols <- if (is_time_course) "RV" else c("RV", "GR")
  plate_cols <- well_cols <- character(0)
  if (is_time_course) {
    plate_cols <- setdiff(nested_confounders, duration_name)
    well_cols <- intersect(gDRutils::get_SE_identifiers(se, "well_position"), names(trt))
  }
  out <- vector("list", NROW(se) * NCOL(se))
  ref_rel_viability <- ref_GR_value <- div_time <-
    matrix(NA, nrow = NROW(se), ncol = NCOL(se), dimnames = dimnames(se))
  iterator <- unique(rbind(refs[, c("column", "row")],
                           trt[, c("column", "row")]))


  # Column major order, so go down first.

  # Pre-compute aggregated references per (row, column) to avoid redundant
  # groupby+dcast inside the per-cell loop.
  ref_agg_cache <- list()
  for (iter_idx in seq_len(NROW(iterator))) {
    xi <- iterator[iter_idx, ]
    ri <- xi[["row"]]
    ji <- xi[["column"]]
    cache_key <- paste(ri, ji, sep = "_")
    ref_subset <- refs[.(ri, ji)]
    if (NROW(ref_subset) > 0) {
      ref_agg_cache[[cache_key]] <- list(
        agg = aggregate_ref(ref_subset, control_mean_fxn,
                            fill_missing = !is_time_course),
        control_types = unique(ref_subset$control_type)
      )
    }
  }

  out <- gDRutils::loop(seq_len(NROW(iterator)), function(row) {

    x <- iterator[row, ]
    i <- x[["row"]]
    j <- x[["column"]]
    cdata_subset <- cdata[j]
    rdata_subset <- rdata[i]

    cl_name <- cdata_subset[[cl_names]]
    ref_div_time <- cdata_subset[[cell_ref_div_col]]

    duration <- rdata_subset[[duration_name]]

    ref_df <- refs[.(i, j)]
    trt_df <- trt[.(i, j)]

    cache_key <- paste(i, j, sep = "_")
    cached <- ref_agg_cache[[cache_key]]
    all_readouts_df <- merge_trt_with_cached_ref(cached,
                                                 trt_df,
                                                 nested_confounders,
                                                 fill_missing = !is_time_course)
    normalized <- data.table::data.table(
      matrix(NA, nrow = NROW(trt_df), ncol = length(norm_cols))
    )
    colnames(normalized) <- c(norm_cols)

    if (is_time_course && !"UntrtReadout" %in% names(all_readouts_df)) {
      data.table::set(all_readouts_df, j = "UntrtReadout", value = NA_real_)
    }
    if (is_time_course) {
      # a vehicle of 0 is no denominator: the frame has no RV, as one without a vehicle reading
      data.table::set(all_readouts_df, i = which(all_readouts_df$UntrtReadout == 0),
                      j = "UntrtReadout", value = NA_real_)
    }

    # Normalized treated. The RV of a time-course frame is not stored: the value
    # of a window is the mean of its frames, rounded once.
    rv <- all_readouts_df$CorrectedReadout / all_readouts_df$UntrtReadout
    normalized$RV <- if (is_time_course) rv else round(rv, ndigit_rounding)

    if (is_time_course) {
      no_vehicle <- .frames_without_vehicle(
        all_readouts_df, nested_confounders, duration_name, cl_name
      )
    } else {
      normalized$GR <- calculate_GR_value(
        rel_viability = normalized$RV,
        corrected_readout = all_readouts_df$CorrectedReadout,
        day0_readout = all_readouts_df$Day0Readout,
        untrt_readout = all_readouts_df$UntrtReadout,
        ndigit_rounding = ndigit_rounding,
        duration = duration,
        ref_div_time = ref_div_time
      )
      gr_method <- .gr_method(all_readouts_df$Day0Readout, duration, ref_div_time)
    }

    # Carry over present treated keys.
    keep <- intersect(
      c(nested_identifiers, trt_keys, if (is_time_course) c(plate_cols, well_cols)),
      colnames(all_readouts_df)
    )
    normalized <- cbind(all_readouts_df[, keep, with = FALSE], normalized)
    normalized$row_id <- i
    normalized$col_id <- j
    if (is_time_course) {
      # the frames of a well, to be taken to the windows below
      return(list(df = normalized, no_vehicle = no_vehicle))
    }
    n_rows <- NROW(normalized)
    normalized <- data.table::melt(normalized,
                                   measure.vars = norm_cols,
                                   variable.name = "normalization_type",
                                   value.name = "x")
    rownames <- paste(
      rep(seq_len(n_rows), length(norm_cols)),
      normalized$normalization_type,
      sep = "_"
    )
    list(
      df = S4Vectors::DataFrame(normalized, row.names = rownames),
      gr = data.table::data.table(cell_line = as.character(cl_name), method = gr_method)
    )
  })

  if (is_time_course) {
    # the frames have no vehicle reading: one warning, for the frames that a window uses
    no_vehicle <- data.table::rbindlist(lapply(out, `[[`, "no_vehicle"))
    in_a_window <- Reduce(`|`, lapply(periods, function(w) .in_period(no_vehicle$time, w)))
    .warn_frames_without_vehicle(no_vehicle[in_a_window])

    # RV and GR of every well in every window; the frames are not stored
    tag_info <- .get_untreated_tag_count(rdata)
    vehicle_rows <- rdata[["rn"]][tag_info$ntag == tag_info$num_cols]
    cell_lines <- stats::setNames(as.character(cdata[[cl_names]]), cdata[["rn"]])
    norm_dt <- .time_course_window_values(
      frames = data.table::rbindlist(lapply(out, `[[`, "df")),
      lfc = data.table::copy(lfc_dt),
      periods = periods,
      vehicle_rows = vehicle_rows,
      duration_name = duration_name,
      plate_cols = plate_cols,
      well_cols = well_cols,
      cell_lines = cell_lines,
      ndigit_rounding = ndigit_rounding
    )
    gr_methods <- .time_course_gr_methods(norm_dt, cell_lines)
    norm <- BumpyMatrix::splitAsBumpyMatrix(
      S4Vectors::DataFrame(norm_dt[, !c("row_id", "col_id"), with = FALSE]),
      row = factor(norm_dt$row_id, levels = rownames(se)),
      col = factor(norm_dt$col_id, levels = colnames(se))
    )
  } else {
    # How GR was computed for each drug x cell line pair; the messages used to be
    # collected inside the loop function, where they never reached this point.
    gr_methods <- data.table::rbindlist(lapply(out, `[[`, "gr"))
    out <- lapply(out, `[[`, "df")
    no_gr <- sort(unique(gr_methods$cell_line[gr_methods$method == "none"]))
    if (length(no_gr) > 0L) {
      futile.logger::flog.warn(.no_gr_message(no_gr))
    }

    out <- S4Vectors::DataFrame(do.call("rbind", out))

    norm <- BumpyMatrix::splitAsBumpyMatrix(
      out[!colnames(out) %in% c("row_id", "col_id")],
      row = out$row_id,
      col = out$col_id
    )
  }

  SummarizedExperiment::assays(se)[[normalized_assay]] <- norm
  settings <- list(
    data_type = data_type,
    nested_identifiers = nested_identifiers,
    nested_confounders = nested_confounders,
    ndigit_rounding = ndigit_rounding,
    control_assay = control_assay,
    raw_treated_assay = raw_treated_assay,
    normalized_assay = normalized_assay
  )
  if (is_time_course) {
    # method, keys and n_without_time0 stay at the top level, where the readers
    # of the provenance (gDRplots) find them
    settings <- c(
      settings,
      lfc_settings[intersect(names(lfc_settings), c("method", "keys", "n_without_time0"))]
    )
    settings$periods <- periods
    # the frames that each window holds, as compute_growth_rates() reads them
    frames_of <- get_period_timepoints(se, periods, lfc_assay = "LogFoldChange")
    settings$timepoints <- stats::setNames(frames_of$timepoints, frames_of$period)
    settings$rv <- paste(
      "per well, the mean over the frames of the window [start, end) of CorrectedReadout over",
      "the control_mean_fxn of the vehicle readouts of the same plate, cell line and duration;",
      "frames without a value are left out"
    )
    # the record of the other types, which gDRplots reads, and the definition of the window GR
    settings$gr <- c(
      .summarize_gr_methods(gr_methods),
      list(description = paste(
        "per well, 2^(slope of LogFoldChange over Duration x 24 / control slope) - 1 over all the",
        "frames of the window; the control slope is the mean over the vehicle wells of the same",
        "plate, cell line and window"
      ))
    )
  } else {
    settings$gr <- .summarize_gr_methods(gr_methods)
  }
  gDRutils::record_processing_step(
    se, "normalize",
    settings = settings,
    fns = list(control_mean_fxn = control_mean_fxn)
  )
}


#' One log line for the cell lines without a GR value
#'
#' A screen without day 0 plates or division times can have hundreds of such cell
#' lines, so the message gives the count and the first few names.
#'
#' @param no_gr character vector of cell line names.
#' @param n_shown integer; number of names to list.
#' @return string.
#' @keywords internal
#' @noRd
.no_gr_message <- function(no_gr, n_shown = 5L) {
  shown <- no_gr[seq_len(min(n_shown, length(no_gr)))]
  more <- if (length(no_gr) > length(shown)) sprintf(" and %d more", length(no_gr) - length(shown)) else ""
  sprintf("could not calculate GR values for %d cell line(s): %s%s",
          length(no_gr), toString(sQuote(shown, FALSE)), more)
}


#' How GR was computed for each drug x cell line pair of time-course data
#'
#' The GR of a window is made from the \code{LogFoldChange}, the change from the
#' reading at time 0 of the well (method \code{"day0"}); the division time is not
#' used. A pair with no GR value in any window has the method \code{"none"}.
#'
#' @param norm_dt data.table of the RV and GR of the windows, with \code{row_id},
#'   \code{col_id}, \code{normalization_type} and \code{x}.
#' @param cell_lines named character vector; the cell line of every column of the SE.
#' @return data.table with columns \code{cell_line} and \code{method}, one row
#'   per pair, as \code{.summarize_gr_methods()} takes it.
#' @keywords internal
#' @noRd
.time_course_gr_methods <- function(norm_dt, cell_lines) {
  gr <- norm_dt[norm_dt$normalization_type == "GR"]
  pairs <- gr[, list(has_gr = any(!is.na(x))), by = c("row_id", "col_id")]
  data.table::data.table(
    cell_line = unname(cell_lines[as.character(pairs$col_id)]),
    method = ifelse(pairs$has_gr, "day0", "none")
  )
}


#' Summarize how GR was computed, for the provenance of normalize_SE()
#'
#' Counts drug x cell line pairs per method and lists the cell lines that used the
#' reference division time or got no GR value. The lists are left out when they
#' would make the record large (e.g. a screen without day 0 plates); the division
#' times themselves are in colData.
#'
#' @param gr_methods data.table with columns \code{cell_line} and \code{method}.
#' @return named list.
#' @keywords internal
#' @noRd
.summarize_gr_methods <- function(gr_methods) {
  methods <- c("day0", "ref_div_time", "none")
  counts <- vapply(methods, function(m) sum(gr_methods$method == m), integer(1))
  lines_for <- function(m) {
    lines <- sort(unique(gr_methods$cell_line[gr_methods$method == m]))
    if (length(lines) > 0L && as.numeric(utils::object.size(lines)) <= 4096) lines
  }
  out <- list(
    n_pairs = counts,
    ref_div_time_cell_lines = lines_for("ref_div_time"),
    no_gr_cell_lines = lines_for("none")
  )
  out[!vapply(out, is.null, logical(1))]
}



# fill_missing: whether a control missing for a combination of the nested
# confounders is replaced by the mean over the combinations present (the
# end-point rule); time-course leaves it NA.
#' @keywords internal
aggregate_ref <- function(ref_df, control_mean_fxn, fill_missing = TRUE) {

  checkmate::assert_data_table(ref_df)
  data_columns <- setdiff(colnames(ref_df), c("row", "column", "isDay0"))
  corr_readout <- "CorrectedReadout"
  ref_cols <- ref_df[, data_columns, with = FALSE]
  group_cols <- setdiff(names(ref_cols), corr_readout)
  additional_cov <- setdiff(group_cols, "control_type")
  # reformulate() takes one response, so several covariates are joined by hand
  response <- if (length(additional_cov) == 0) {
    "."
  } else {
    paste(sprintf("`%s`", additional_cov), collapse = " + ")
  }
  aggregate_formula <- stats::as.formula(paste(response, "~ control_type"))

  ref_df_aggregate <- unique(ref_cols[, (control_mean_fxn(get(corr_readout))), by = eval(group_cols)])
  ref_df_dcast <- data.table::dcast(ref_df_aggregate,
                                    aggregate_formula,
                                    value.var = "V1")
  cleaned_df <- ref_df_dcast[!rowSums(is.na(ref_df_dcast)) >=
                               length(setdiff(names(ref_df_dcast), group_cols)), ]
  if (!fill_missing) {
    return(cleaned_df)
  }
  fill_NA_by_mean(cleaned_df, cleaned_df, unique(ref_df$control_type))
}


#' @keywords internal
normalize_SE_time_course <- function(se_tc) {

  # Extract RawTreated as a long data.table to perform vectorized operations
  dt <- gDRutils::convert_se_assay_to_dt(se_tc, "RawTreated")

  # Identify Duration column (support various standard names)
  dur_col <- gDRutils::get_env_identifiers("duration")
  if (!dur_col %in% names(dt)) {
    msg_a <- "Duration column '%s' not found in data. "
    msg_b <- "Please check your data or 'duration' identifier configuration."
    f_msg <- paste0(msg_a, msg_b)
    stop(sprintf(f_msg, dur_col))
  }

  # Filter T0 values
  # We assume T0 is defined by Duration == 0
  day0 <- dt[get(dur_col) == 0, ]

  if (NROW(day0) == 0) {
    warning("normalize_SE_time_course: No time=0 data found. returning SE unchanged.")
    return(se_tc)
  }

  # Define keys to match T0 to time series: usually Barcode + Well
  keys <- c(gDRutils::get_env_identifiers("barcode")[1], gDRutils::get_env_identifiers("well_position"))

  # Prepare T0 map
  day0_map <- day0[, c(keys, "ReadoutValue"), with = FALSE]
  data.table::setnames(day0_map, "ReadoutValue", "ReadoutValue_T0")

  # Merge T0 back to main data
  dt_norm <- merge(dt, day0_map, by = keys, all.x = TRUE)

  # Calculate Log2 Fold Change: log2(Readout(t)) - log2(Readout(t=0))
  # This quantifies the number of doublings (or halving) relative to the start.
  dt_norm[, LogFoldChange := log2(ReadoutValue) - log2(ReadoutValue_T0)]

  # Prepare the values for the BumpyMatrix
  # Cleanup intermediate columns, keeping LogFoldChange for clarity in the new assay.
  dt_norm[, c("ReadoutValue", "CorrectedReadout", "ReadoutValue_T0") := NULL]

  # Convert back to BumpyMatrix
  # 'convert_se_assay_to_dt' includes rId and cId which we need for splitting
  bm <- BumpyMatrix::splitAsBumpyMatrix(
    dt_norm[, !c("rId", "cId"), with = FALSE],
    row = dt_norm$rId,
    col = dt_norm$cId
  )

  SummarizedExperiment::assays(se_tc)[["LogFoldChange"]] <- bm
  gDRutils::record_processing_step(
    se_tc, "normalize",
    settings = list(
      data_type = gDRutils::get_supported_experiments("time-course"),
      method = "log2(ReadoutValue) - log2(ReadoutValue at Duration 0), matched by plate and well",
      keys = keys,
      n_without_time0 = sum(is.na(dt_norm$LogFoldChange))
    )
  )
}


#' Stop on a time-course SE that predates gDRcore 1.11.10
#'
#' Before gDRcore 1.11.10 the duration of a time-course SE was not a nested
#' identifier: \code{create_SE()} left it among the treatment columns
#' (\code{gDRutils::split_SE_components()} counts the duration as a drug
#' column), so every duration was a row of the SE with the duration in
#' \code{rowData}, and the nested data of \code{RawTreated} had no duration
#' column. Since 1.11.10 the duration is nested (see
#' \code{.get_default_time_course_nested_identifiers()}), is absent from
#' \code{rowData}, and one row of the SE holds all the durations of a
#' treatment. The standard steps read the duration from the nested data and
#' cannot process the old layout: the nested data have no duration column, so
#' every well is dropped as a reading at time 0, and the rows that only have
#' readings at time 0 make the assay shorter than the SE.
#'
#' The old layout is told apart by where the duration is held: it is a column of
#' \code{rowData} and it is not a column of the nested data of the raw treated
#' assay. That assay is the one to read: the \code{LogFoldChange} of an old
#' object does have a duration column, because
#' \code{normalize_SE_time_course()} merges \code{rowData} into it. The current
#' layout is never rejected: its \code{rowData} has no duration column, and an SE
#' that has the duration both in \code{rowData} and in the nested data is taken
#' as current, since the standard steps read the nested one. The controls are
#' not read, so the placeholder controls of an object made since 1.11.10 (nested
#' duration) pass; \code{.rebuild_time_course_controls()} rebuilds them.
#'
#' @param se time-course \code{SummarizedExperiment}.
#' @param raw_treated_assay name of the raw treated assay.
#' @return \code{se}, invisibly, when the layout is the current one; otherwise
#' an error of class \code{"gDRcore_legacy_time_course_layout"} that names the
#' duration column, its place and the assay.
#' @keywords internal
#' @noRd
.assert_time_course_layout <- function(se, raw_treated_assay) {
  duration_name <- gDRutils::get_SE_identifiers(se, "duration", simplify = TRUE)
  row_data <- SummarizedExperiment::rowData(se)
  in_row_data <- duration_name %in% colnames(row_data)
  nested <- duration_name %in% BumpyMatrix::commonColnames(
    SummarizedExperiment::assay(se, raw_treated_assay, withDimnames = FALSE)
  )
  if (!in_row_data || nested) {
    return(invisible(se))
  }

  msg <- sprintf(
    paste(
      "This time-course SE predates gDRcore 1.11.10 and cannot be normalized:",
      "its duration ('%s') is a column of rowData (%d distinct value(s) over %d rows)",
      "and not a column of the nested '%s' data.",
      "Rebuild the object with create_SE() from its raw data."
    ),
    duration_name,
    length(unique(row_data[[duration_name]])),
    NROW(se),
    raw_treated_assay
  )
  stop(errorCondition(
    msg,
    duration = duration_name,
    raw_treated_assay = raw_treated_assay,
    class = "gDRcore_legacy_time_course_layout",
    call = NULL
  ))
}


#' Rebuild the controls of a time-course SE from its vehicle wells
#'
#' An SE made before the vehicle wells were stored has placeholders in its
#' controls (\code{NA} readouts and no duration). The vehicle wells are rows of
#' \code{RawTreated}, so the controls are made again from them, as
#' \code{create_SE()} makes them: the vehicle readings of the cell line, with the
#' plate and the duration, copied into every row of the SE, and the Day0
#' placeholder (each well has its own reading at time 0). An SE whose controls
#' hold readings with a duration is returned as it is. An SE of the layout
#' before gDRcore 1.11.10 is refused (\code{.assert_time_course_layout()}): its
#' nested data have no duration to rebuild the controls from.
#'
#' @param se time-course \code{SummarizedExperiment}.
#' @param control_assay,raw_treated_assay names of the assays.
#' @param nested_confounders character vector; the columns the vehicle is matched on, besides the
#' duration; the plate is always one of them.
#' @return \code{se}.
#' @keywords internal
#' @noRd
.rebuild_time_course_controls <- function(se, control_assay, raw_treated_assay, nested_confounders = NULL) {
  .assert_time_course_layout(se, raw_treated_assay)
  duration_name <- gDRutils::get_SE_identifiers(se, "duration", simplify = TRUE)
  ctl <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assays(se)[[control_assay]]
  ))
  has_readings <- "control_type" %in% names(ctl) &&
    any(ctl$control_type %in% "UntrtReadout" & !is.na(ctl$CorrectedReadout))
  if (duration_name %in% names(ctl) && has_readings) {
    return(se)
  }

  trt <- data.table::as.data.table(
    gDRutils::convert_se_assay_to_dt(se, raw_treated_assay)
  )
  tag_info <- .get_untreated_tag_count(trt)
  vehicle <- trt[tag_info$ntag == tag_info$num_cols, ]
  barcode_cols <- intersect(
    gDRutils::get_SE_identifiers(se, "barcode", simplify = TRUE), names(trt)
  )
  # the columns that create_SE() keeps in the controls: the nested confounders, so that the
  # vehicle is matched on all of them (not on the plate only), and the duration
  keep <- intersect(
    c("CorrectedReadout", "record_id", barcode_cols, nested_confounders, duration_name), names(vehicle)
  )
  rn <- rownames(se)
  cn <- colnames(se)

  untrt <- vehicle[, c("cId", keep), with = FALSE]
  data.table::set(untrt, j = c("control_type", "isDay0"), value = list("UntrtReadout", FALSE))
  no_vehicle <- setdiff(cn, untrt$cId)
  placeholder <- function(type, cells) {
    data.table::data.table(cId = cells, control_type = type,
                           CorrectedReadout = NA_real_, isDay0 = FALSE)
  }
  per_cell <- data.table::rbindlist(
    list(untrt, placeholder("UntrtReadout", no_vehicle), placeholder("Day0Readout", cn)),
    fill = TRUE
  )

  # every row of the SE holds the controls of its cell line
  full <- per_cell[rep(seq_len(NROW(per_cell)), each = length(rn)), ]
  data.table::set(full, j = "rId", value = rep(rn, times = NROW(per_cell)))
  SummarizedExperiment::assay(se, control_assay, withDimnames = FALSE) <- BumpyMatrix::splitAsBumpyMatrix(
    S4Vectors::DataFrame(full[, !c("rId", "cId"), with = FALSE]),
    row = factor(full$rId, levels = rn),
    column = factor(full$cId, levels = cn)
  )
  se
}


#' The plate, cell line and time of the readings that have no vehicle reading
#'
#' @param readouts data.table of the treated readings of a cell with their
#' \code{UntrtReadout}.
#' @param nested_confounders character vector; the plate and the duration.
#' @param duration_name name of the duration column.
#' @param cell_line name of the cell line of the cell.
#' @return data.table with the columns plate, cell_line and time.
#' @keywords internal
#' @noRd
.frames_without_vehicle <- function(readouts, nested_confounders, duration_name, cell_line) {
  plate_col <- setdiff(nested_confounders, duration_name)[1L]
  missing_idx <- is.na(readouts$UntrtReadout) & !is.na(readouts$CorrectedReadout)
  unique(data.table::data.table(
    plate = if (is.na(plate_col)) NA_character_ else as.character(readouts[[plate_col]][missing_idx]),
    cell_line = rep(as.character(cell_line), sum(missing_idx)),
    time = readouts[[duration_name]][missing_idx]
  ))
}

#' One warning for the frames that have no vehicle reading
#'
#' @param missing data.table from \code{.frames_without_vehicle()}, of all cells.
#' @param n_shown integer; number of frames to list.
#' @return \code{NULL}, invisibly.
#' @keywords internal
#' @noRd
.warn_frames_without_vehicle <- function(missing, n_shown = 5L) {
  missing <- unique(missing)
  if (NROW(missing) == 0L) {
    return(invisible(NULL))
  }
  data.table::setorderv(missing, c("plate", "cell_line", "time"), na.last = TRUE)
  shown <- missing[seq_len(min(n_shown, NROW(missing)))]
  more <- if (NROW(missing) > NROW(shown)) {
    sprintf(" and %d more", NROW(missing) - NROW(shown))
  } else {
    ""
  }
  warning(
    sprintf(
      "no vehicle reading for %d plate, cell line and time combination(s), RV is NA there: %s%s",
      NROW(missing),
      toString(sprintf("plate '%s', cell line '%s', time %s",
                       shown$plate, shown$cell_line, format(shown$time))),
      more
    ),
    call. = FALSE
  )
  invisible(NULL)
}


#' @keywords internal
fill_NA_by_mean <- function(dt, ref_df, cols) {
  for (col in cols) {
    if (col %in% names(dt)) {
      na_idx <- which(is.na(dt[[col]]))
      if (length(na_idx)) {
        data.table::set(dt, na_idx, col, mean(ref_df[[col]], na.rm = TRUE))
      }
    }
  }
  dt
}

#' @keywords internal
merge_trt_with_ref <- function(ref_df,
                               trt_df,
                               nested_confounders,
                               control_mean_fxn,
                               fill_missing = TRUE) {

  # pad the ref_df for missing values based on nested_keys
  # (uses mean across all available values)
  control_types <- unique(ref_df$control_type)
  ref_df <- aggregate_ref(ref_df,
                          control_mean_fxn = control_mean_fxn,
                          fill_missing = fill_missing)

  # Merge to ensure that the proper discard_key values are mapped.
  all_readouts_df <- if (length(nested_confounders)) {
    ref_df[trt_df, on = nested_confounders]
  } else {
    cbind(trt_df, ref_df)
  }

  # Backfill missing values when the `nested_keys` are not matching with an average.
  # This is necessary if a control is only present on another plate
  if (!fill_missing) {
    return(all_readouts_df)
  }
  fill_NA_by_mean(all_readouts_df, ref_df, control_types)
}

#' @keywords internal
merge_trt_with_cached_ref <- function(cached,
                                      trt_df,
                                      nested_confounders,
                                      fill_missing = TRUE) {
  if (is.null(cached)) {
    return(merge_trt_with_ref(
      data.table::data.table(control_type = character(0),
                             CorrectedReadout = numeric(0)),
      trt_df, nested_confounders, mean, fill_missing = fill_missing
    ))
  }

  ref_agg <- cached$agg
  control_types <- cached$control_types

  all_readouts_df <- if (length(nested_confounders)) {
    ref_agg[trt_df, on = nested_confounders]
  } else {
    cbind(trt_df, ref_agg)
  }

  if (!fill_missing) {
    return(all_readouts_df)
  }
  fill_NA_by_mean(all_readouts_df, ref_agg, control_types)
}
