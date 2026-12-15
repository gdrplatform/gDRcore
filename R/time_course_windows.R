####
# RV and GR of the defined windows of a time-course SE
#
# normalize_SE() makes the RV of every frame with the end-point code (the readout over
# the trimmed mean of the vehicle readings of the same plate, cell line and frame).
# Nothing of it is stored: the values of the SE are those of the windows (periods).
#   RV of a window: per well, the mean of the per-frame RV over the frames of the
#     half-open window [start, end), as .in_period() reads it, so the frame at the
#     start belongs to the window.
#   GR of a window: per well, 2^(slope / control slope) - 1, the slope of the
#     LogFoldChange over the duration (doublings per day) over all the frames of the
#     window, the control slope the mean of the slopes of the vehicle wells of the same
#     plate, cell line and window. The slope and the control rate are those of
#     compute_growth_rates() (.well_rates_by_window(), .plate_baseline_rates()).
# The mean over the replicate wells is the business of average_SE().
####

#' Resolve the windows of a time-course SE
#'
#' \code{NULL} is one window named \code{"all"} that covers the whole series: it
#' starts at the first frame and ends after the last one (the windows are
#' half-open, so the end is one unit past the last frame).
#'
#' @param periods \code{NULL} or a named list of two-element numeric windows, as
#' \code{\link{fit_SE.timecourse}} takes them.
#' @param durations numeric vector of the times of the frames of the SE.
#' @return named list of windows.
#' @keywords internal
#' @noRd
.resolve_time_course_periods <- function(periods, durations) {
  if (is.null(periods)) {
    durations <- durations[!is.na(durations)]
    if (length(durations) == 0L) {
      stop("the time-course data have no frame with a duration")
    }
    return(list(all = c(min(durations), max(durations) + 1)))
  }
  .assert_time_course_periods(periods)
  periods
}


#' Check the windows of a time-course SE
#'
#' The rule of \code{compute_growth_rates()} for what a window is
#' (\code{.assert_periods()}), and a name for each window.
#'
#' @param periods named list of two-element numeric windows.
#' @return \code{NULL}, invisibly; called for the assertions.
#' @keywords internal
#' @noRd
.assert_time_course_periods <- function(periods) {
  # the message of .assert_periods() does not name the window that ends before it starts
  reversed <- vapply(periods, function(w) {
    is.numeric(w) && length(w) == 2L && !anyNA(w) && w[1L] >= w[2L]
  }, logical(1))
  if (any(reversed)) {
    stop(sprintf("a window of 'periods' must start before it ends, not %s",
                 toString(sprintf("'%s' [%s, %s)", names(periods)[reversed],
                                  vapply(periods[reversed], `[`, numeric(1), 1L),
                                  vapply(periods[reversed], `[`, numeric(1), 2L)))),
         call. = FALSE)
  }
  .assert_periods(periods)
  if (anyDuplicated(names(periods)) > 0L) {
    stop(sprintf("the names of 'periods' must be unique, found twice: %s",
                 toString(unique(names(periods)[duplicated(names(periods))]))), call. = FALSE)
  }
  invisible(NULL)
}


#' The warning of the values that the windows could not compute
#'
#' One warning for all the combinations of plate, cell line and window of a
#' kind; it names the first \code{n_shown} and counts the rest.
#'
#' @param what string; what the combinations lack.
#' @param detail character vector; one line for each combination.
#' @param n_shown integer; number of combinations to name.
#' @return \code{NULL}, invisibly.
#' @keywords internal
#' @noRd
.warn_windows <- function(what, detail, n_shown = 5L) {
  if (length(detail) == 0L) {
    return(invisible(NULL))
  }
  more <- if (length(detail) > n_shown) sprintf(" and %d more", length(detail) - n_shown) else ""
  warning(
    sprintf("%s (%d plate, cell line and window combination(s)): %s%s",
            what, length(detail), toString(utils::head(detail, n_shown)), more),
    call. = FALSE
  )
  invisible(NULL)
}


#' The RV and the GR of every well in every window
#'
#' @details
#' Frames without a value. A frame without a vehicle reading has no RV
#' (\code{NA}, \code{normalize_SE()} warns for it). The RV of a window is the mean
#' of the frames that have a value, one warning names the plate, cell line and
#' window with the number of frames dropped, and it is \code{NA} when no frame of
#' the window has a value.
#'
#' GR needs two frames of the well in the window and a control slope that is
#' positive (the rule of \code{\link{compute_growth_rates}}); otherwise it is
#' \code{NA} with a warning. A frame whose \code{LogFoldChange} is infinite (a
#' readout of 0) is left out of the slope, with a warning. A window without any
#' frame makes no row, with a warning.
#'
#' A vehicle of 0 is no denominator: the frame has no RV, as a frame without a
#' vehicle reading.
#'
#' @param frames \code{data.table} of the RV of every well and frame: \code{row_id},
#' \code{col_id}, the plate and well columns, the duration, \code{RV}, and the
#' columns to carry over (concentration and treatment keys).
#' @param lfc \code{data.table} of the \code{LogFoldChange} assay with \code{row},
#' \code{column}, the plate and well columns and the duration.
#' @param periods named list of windows, see \code{.resolve_time_course_periods()}.
#' @param vehicle_rows character vector; the rows of the SE that are the vehicle.
#' @param duration_name,plate_cols,well_cols names of the columns.
#' @param cell_lines named character vector; the cell line of every column of the SE.
#' @param ndigit_rounding integer; digits of the stored values.
#' @return \code{data.table} with \code{row_id}, \code{col_id}, the carried columns,
#' \code{period}, \code{normalization_type} (RV and GR) and \code{x}, one row of
#' each type for every well and window.
#' @keywords internal
#' @noRd
.time_course_window_values <- function(frames, lfc, periods, vehicle_rows,
                                       duration_name, plate_cols, well_cols,
                                       cell_lines, ndigit_rounding) {
  well_key <- c("row_id", "col_id", plate_cols, well_cols)
  carried <- setdiff(names(frames), c(well_key, duration_name, "RV"))
  label <- function(dt, period) {
    sprintf("plate '%s', cell line '%s', window '%s'",
            if (length(plate_cols)) do.call(paste, c(dt[, plate_cols, with = FALSE], sep = "/")) else "-",
            cell_lines[dt$col_id], period)
  }

  # RV of the windows: the mean over the frames that have a value, per well
  dropped <- character(0)
  rv <- data.table::rbindlist(lapply(names(periods), function(p) {
    inside <- .in_period(frames[[duration_name]], periods[[p]])
    in_window <- frames[inside]
    if (NROW(in_window) == 0L) {
      return(NULL)
    }
    lost <- in_window[is.na(RV), list(n = data.table::uniqueN(get(duration_name))),
                      by = c("col_id", plate_cols)]
    dropped <<- c(dropped, if (NROW(lost)) {
      sprintf("%s: %d frame(s) dropped", label(lost, p), lost$n)
    })
    per_well <- in_window[, list(
      x = if (all(is.na(RV))) NA_real_ else mean(RV, na.rm = TRUE)
    ), by = c(well_key, carried)]
    per_well[, period := p]
    per_well
  }))
  no_frame <- setdiff(names(periods), rv$period)
  if (length(no_frame) > 0L) {
    warning(sprintf("no frame in the window(s) %s, so they make no RV and GR value",
                    toString(sprintf("'%s' [%s, %s)", no_frame,
                                     vapply(periods[no_frame], `[`, numeric(1), 1L),
                                     vapply(periods[no_frame], `[`, numeric(1), 2L)))),
            call. = FALSE)
  }
  if (NROW(rv) == 0L) {
    stop(sprintf(
      "no window of 'periods' holds a frame of the time-course data (frames from %s to %s)",
      format(min(frames[[duration_name]], na.rm = TRUE)), format(max(frames[[duration_name]], na.rm = TRUE))
    ), call. = FALSE)
  }
  .warn_windows("the RV of a window is the mean of the frames that have a value, NA where none has",
                dropped)
  rv_rows <- data.table::copy(rv)
  rv_rows[, x := round(x, ndigit_rounding)]
  rv_rows[, normalization_type := "RV"]

  # GR of the windows: the slope of every well, over the control slope of its plate
  lfc <- lfc[!is.na(lfc[["LogFoldChange"]]) & !is.na(lfc[[duration_name]])]
  lfc <- .drop_infinite_lfc(lfc, "LogFoldChange", duration_name, periods, plate_cols, well_cols)
  rate_by <- c("row", "column", plate_cols, well_cols)
  rates <- .well_rates_by_window(
    lfc, periods, .default_rate_fn(duration_name, "LogFoldChange"), duration_name, rate_by
  )
  if (NROW(rates) == 0L) {
    # no well has two frames in any window: the table has no columns yet
    rates <- data.table::data.table(
      row_id = character(0), col_id = character(0),
      lfc[0L, c(plate_cols, well_cols), with = FALSE],
      rate = numeric(0), period = character(0)
    )
  } else {
    data.table::setnames(rates, c("row", "column"), c("row_id", "col_id"))
  }
  wells <- unique(rv[, c(well_key, carried, "period"), with = FALSE])
  gr <- merge(wells, rates, by = c(well_key, "period"), all.x = TRUE, sort = FALSE)
  base <- .plate_baseline_rates(
    rates, rates$row_id %in% vehicle_rows,
    agg_by = c("row_id", "col_id", "period"), cl_col = "col_id", plate_col = plate_cols
  )
  gr <- merge(gr, base, by = c("col_id", plate_cols, "period"), all.x = TRUE, sort = FALSE)
  # a control slope that is not positive is not a valid denominator, as in compute_growth_rates()
  usable <- !is.na(gr$rate_0_plate) & gr$rate_0_plate > sqrt(.Machine$double.eps)
  gr[, x := data.table::fifelse(usable & !is.na(rate),
                                round(2 ^ (rate / rate_0_plate) - 1, ndigit_rounding),
                                NA_real_)]
  per_plate <- function(rows) {
    if (NROW(rows) == 0L) {
      return(character(0))
    }
    rows <- unique(rows[, c("col_id", plate_cols, "period"), with = FALSE])
    label(rows, rows$period)
  }
  .warn_windows("GR is NA, the well has fewer than two frames in the window",
                per_plate(gr[is.na(rate)]))
  .warn_windows("GR is NA, there is no control slope",
                per_plate(gr[!is.na(rate) & is.na(rate_0_plate)]))
  .warn_windows("GR is NA, the control slope is not positive",
                per_plate(gr[!is.na(rate) & !is.na(rate_0_plate) & !usable]))
  gr_rows <- gr[, c(well_key, carried, "period", "x"), with = FALSE]
  gr_rows[, normalization_type := "GR"]

  out <- data.table::rbindlist(list(
    rv_rows[, c("row_id", "col_id", carried, "period", "normalization_type", "x"), with = FALSE],
    gr_rows[, c("row_id", "col_id", carried, "period", "normalization_type", "x"), with = FALSE]
  ))
  data.table::setorderv(out, c("row_id", "col_id"))
  out[]
}
