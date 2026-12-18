####
# fit_SE.timecourse — time-course growth-rate fitting
####
#
# Two-stage pipeline:
#   Stage 1 (compute_growth_rates): per time-window growth rate +
#            DMSO normalization → NormalizedGrowthRate per
#            (Drug, Concentration, CellLine, period).
#   Stage 2 (apply_fit): logistic fit on NormalizedGrowthRate ~ log10(Conc)
#            per (Drug, CellLine, period) → GR50/GRmax/EC50/Hill/r2.
#
# Both stages are pluggable: `rate_fn` replaces the growth-rate estimator and
# `fit_fn` replaces the dose-response fit, mirroring the custom fit interface
# available for single-agent and combination data.


#' fit_SE for time-course (Incucyte) screens
#'
#' Two-stage pipeline for time-course dose-response data:
#' \enumerate{
#'   \item Compute growth rates per user-defined time window and normalise them
#'     to the control of the reference period (\code{\link{compute_growth_rates}}).
#'   \item Fit a 3-parameter Hill (logistic) curve on the
#'     \code{NormalizedGrowthRate ~ log10(Concentration)} dose-response for
#'     each \code{(Drug, CellLine, period)} combination.
#' }
#'
#' The \code{LogFoldChange} assay consumed by this function is produced by
#' \code{\link[gDRcore]{normalize_SE}} when \code{data_type = "time-course"}.
#'
#' Both stages accept a replacement function, so custom fitting works for
#' time-course data the same way it does for single-agent and combination
#' screens.  The two stages can also be run separately:
#' \code{\link{compute_growth_rates}} returns the growth rate table (controls
#' included) and \code{\link{growth_rates_to_se}} turns it into the input of
#' \code{\link{apply_fit}} with \code{data_type = "time-course-metrics"}.
#'
#' @param se \code{\link[SummarizedExperiment]{SummarizedExperiment}} with a
#'   \code{LogFoldChange} assay (output of \code{normalize_SE} for
#'   \code{data_type = "time-course"}).
#' @param periods named list of numeric vectors of length 2; each element
#'   defines a half-open time window \code{c(start_hour, end_hour)} used for
#'   growth-rate calculation: a timepoint is used when
#'   \code{start_hour <= Duration < end_hour}, so contiguous windows partition
#'   the time-course without dropping the shared boundary.
#'   At minimum \code{periods$early} must be provided.
#'   Example: \code{list(early = c(0, 48), mid = c(48, 96), late = c(96, 144))}.
#' @param normalization_map named character vector mapping \emph{every} period
#'   name to the reference period for DMSO normalization, or \code{"None"} to
#'   keep the raw growth rate.  Its names must match \code{names(periods)}
#'   exactly and its values must be \code{"None"} or an existing period name.
#'   Example: \code{c(early = "None", mid = "early", late = "early")}.
#' @param lfc_assay string; name of the log-fold-change assay in \code{se}.
#'   Defaults to the \code{input_assay} of the \code{"time-course"} fit profile.
#' @param metrics_assay string; name of the output metrics assay.
#'   Default \code{"Metrics"}.
#' @param rate_fn function or \code{NULL}; growth-rate estimator passed to
#'   \code{\link{compute_growth_rates}}.  \code{NULL} uses the default
#'   \code{lm(LogFoldChange ~ Duration)} slope.
#' @param fit_fn function or \code{NULL}; dose-response fit applied to each
#'   \code{normalization_type} slice of the \code{GrowthRates} assay.
#'   \code{NULL} uses \code{\link{fit_drug_response_metrics}} on
#'   \code{NormalizedGrowthRate}.  When a custom function is supplied,
#'   \code{n_point_cutoff}, \code{range_conc}, \code{force_fit},
#'   \code{pcutoff} and \code{cap} are not used.
#' @param fit_source string or \code{NULL}; value recorded in the
#'   \code{fit_source} column.  \code{NULL} records \code{"gDR"} for the default
#'   fit and \code{"custom"} for a user-supplied \code{fit_fn}. \code{"gDR"} is
#'   reserved for the default fit.
#' @param n_point_cutoff integer; minimum number of unique concentrations
#'   required to attempt a curve fit. Default \code{4L}.
#' @param range_conc numeric vector of length 2; concentration range for
#'   \code{x_AOC_range}. Default \code{c(5e-3, 5)}.
#' @param force_fit logical; if \code{TRUE} fit is kept even if not
#'   statistically significant. Default \code{FALSE}.
#' @param pcutoff numeric; p-value threshold for the F-test. Default \code{0.05}.
#' @param cap numeric; upper-capping fold above \code{x_0 = 1}. Default \code{0.1}.
#' @param fit_args named list of extra arguments passed to a custom \code{fit_fn}
#'   after the data.  Must be empty with the default fit, which takes the
#'   arguments above.
#'
#' @return A new \code{SummarizedExperiment} where rows = (Drug, CellLine) and
#'   columns = period names, holding the \code{GrowthRates} assay from stage 1
#'   and the \code{Metrics} assay (or \code{metrics_assay}) from stage 2.  With
#'   the default \code{fit_fn} the metrics are: \code{ec50}, \code{xc50},
#'   \code{h}, \code{x_inf}, \code{x_0}, \code{r2}, \code{x_mean}, \code{x_AOC},
#'   \code{x_AOC_range}, \code{x_max}, \code{fit_type}, \code{N_conc},
#'   \code{maxlog10Concentration}, and \code{period}.  The metadata of
#'   \code{se} is carried over, and the provenance records both stages: the
#'   growth-rate step under \code{steps$growth_rates} and the fit under
#'   \code{fits} (see \code{\link[gDRutils]{get_fit_provenance}}).
#'
#' @examples
#' \dontrun{
#' # After normalize_SE(se_tc, data_type = "time-course"):
#' periods <- list(early = c(0, 48), mid = c(48, 96), late = c(96, 144))
#' norm_map <- c(early = "None", mid = "early", late = "early")
#' se_fit <- fit_SE.timecourse(se_tc, periods = periods,
#'                             normalization_map = norm_map)
#' gDRutils::convert_se_assay_to_dt(se_fit, "Metrics")
#'
#' # Custom growth-rate estimator and custom dose-response fit:
#' se_custom <- fit_SE.timecourse(
#'   se_tc,
#'   periods = periods,
#'   normalization_map = norm_map,
#'   rate_fn = function(dt) 24 * stats::median(diff(dt$LogFoldChange) /
#'                                             diff(dt$Duration)),
#'   fit_fn = function(dt) data.table::data.table(x_mean = mean(dt$NormalizedGrowthRate))
#' )
#' }
#'
#' @seealso \code{\link{compute_growth_rates}} for stage 1 on its own,
#'   \code{\link{fit_SE}} for single-agent fitting,
#'   \code{\link{fit_SE.combinations}} for combination screens,
#'   \code{\link{apply_fit}} for the generic fitting engine.
#'
#' @keywords runDrugResponseProcessingPipeline
#' @export
fit_SE.timecourse <- function(se,
                              periods,
                              normalization_map,
                              lfc_assay = NULL,
                              metrics_assay = "Metrics",
                              rate_fn = NULL,
                              fit_fn = NULL,
                              fit_source = NULL,
                              n_point_cutoff = 4L,
                              range_conc = c(5e-3, 5),
                              force_fit = FALSE,
                              pcutoff = 0.05,
                              cap = 0.1,
                              fit_args = list()) {

  # --- Input validation (stage 1 arguments are validated by compute_growth_rates) ---
  checkmate::assert_string(metrics_assay)
  checkmate::assert_function(fit_fn, null.ok = TRUE)
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_int(n_point_cutoff, lower = 1L)
  checkmate::assert_numeric(range_conc, len = 2L, lower = 0, any.missing = FALSE,
                            finite = TRUE)
  checkmate::assert_true(range_conc[1L] < range_conc[2L])
  checkmate::assert_logical(force_fit, len = 1L)
  checkmate::assert_number(pcutoff, lower = 0, upper = 1)
  checkmate::assert_number(cap, lower = 0)
  checkmate::assert_list(fit_args, names = "unique")
  # the default fit builds its own arguments, so a caller's fit_args would be dropped
  if (is.null(fit_fn) && length(fit_args) > 0L) {
    stop(paste(
      "'fit_args' is only used with a custom 'fit_fn'; set the default fit through",
      "'n_point_cutoff', 'range_conc', 'force_fit', 'pcutoff' and 'cap'"
    ))
  }

  # Both stages read the SE with its own identifiers, not the session's
  checkmate::assert_class(se, "SummarizedExperiment")
  gDRutils::local_SE_identifiers(se)

  # --- Stage 1: growth rates ---
  se_gr <- growth_rates_to_se(
    compute_growth_rates(
      se,
      periods = periods,
      normalization_map = normalization_map,
      lfc_assay = lfc_assay,
      rate_fn = rate_fn
    )
  )

  # The output is a new SE (rows = treatments, columns = periods); keep what the input
  # recorded, together with the growth-rate step that growth_rates_to_se() added.
  se_gr <- .carry_metadata(se, se_gr)

  # --- Stage 2: dose-response fit via apply_fit ---
  # The default fit goes in as gDRutils::fit_drug_response_metrics with fit_args,
  # so its recipe names the function and its settings.
  if (is.null(fit_fn)) {
    fit_fn <- gDRutils::fit_drug_response_metrics
    fit_args <- list(
      x_col = "NormalizedGrowthRate",
      n_point_cutoff = n_point_cutoff,
      range_conc = range_conc,
      force_fit = force_fit,
      pcutoff = pcutoff,
      cap = cap
    )
    default_source <- "gDR"
  } else {
    default_source <- "custom"
  }
  # only the default fit is the native one; a custom fit_fn may not write under "gDR"
  native <- identical(default_source, "gDR")
  if (is.null(fit_source)) {
    fit_source <- default_source
  }

  # Each column of se_gr IS one period (the BumpyMatrix col dimension).
  # Stage 2 uses the "time-course-metrics" profile (slicing by normalization_type="NGR",
  # input_assay="GrowthRates").
  gDRutils::apply_fit(
    se = se_gr,
    fit_fn = fit_fn,
    data_type = "time-course-metrics",
    output_assay = metrics_assay,
    merge = "replace",
    on_error = "warn",
    fit_source = fit_source,
    fit_args = fit_args,
    native = native
  )
}


#' Carry the metadata of the input SE over to a newly built one
#'
#' Entries of \code{to} win, except \code{provenance}, whose steps are merged so
#' that the steps recorded on the input are kept next to the new ones.
#'
#' @param from \code{SummarizedExperiment} the metadata comes from.
#' @param to \code{SummarizedExperiment} built from it.
#' @return \code{to} with the merged metadata.
#' @keywords internal
#' @noRd
.carry_metadata <- function(from, to) {
  md <- S4Vectors::metadata(from)
  new_md <- S4Vectors::metadata(to)
  prov <- md[["provenance"]]
  new_prov <- new_md[["provenance"]]
  if (!is.null(prov) && !is.null(new_prov)) {
    prov$steps[names(new_prov$steps)] <- new_prov$steps
    new_md[["provenance"]] <- prov
  }
  md[names(new_md)] <- new_md
  S4Vectors::metadata(to) <- md
  to
}


#' Compute per-period growth rates for time-course screens
#'
#' Stage 1 of the time-course pipeline: fits a growth rate per well within each
#' time window, aggregates replicates, and normalises the rates to the control
#' wells of a reference period.  The returned table keeps every treatment,
#' controls included, together with the raw rate and its standard deviation, so
#' it can be reported on directly.  Pass it through
#' \code{\link{growth_rates_to_se}} to obtain the stage 2 input, or use
#' \code{\link{fit_SE.timecourse}} to run both stages at once.
#'
#' Growth rates are computed per \code{(Barcode, WellRow, WellColumn, CellLine,
#' Drug, Concentration, partner drug/concentration slots)} group, so
#' single-agent, doublet and triplet arms are never pooled.  Control wells are
#' detected via \code{gDRutils::get_env_identifiers("untreated_tag")}.  Each well
#' is normalized to the mean control rate of its own plate and cell line before
#' the replicates are averaged, so plates that grow at different rates do not
#' widen the spread; a plate without a control of its own falls back to the
#' baseline pooled over all plates, with a warning.
#'
#' @param se \code{\link[SummarizedExperiment]{SummarizedExperiment}} with a
#'   log-fold-change assay.
#' @param periods named list of numeric vectors of length 2; half-open time
#'   windows \code{c(start_hour, end_hour)}, see \code{\link{fit_SE.timecourse}}.
#' @param normalization_map named character vector mapping every period to its
#'   reference period or to \code{"None"}, see \code{\link{fit_SE.timecourse}}.
#' @param lfc_assay string or \code{NULL}; name of the log-fold-change assay.
#'   \code{NULL} uses the \code{input_assay} of the \code{"time-course"} fit
#'   profile (see \code{\link{get_fit_profile}}).
#' @param rate_fn function or \code{NULL}; growth-rate estimator.  It receives a
#'   \code{data.table} holding the timepoints of one well within one window —
#'   including the duration column and the log-fold-change column — and must
#'   return a single numeric value: the growth rate in doublings per day.
#'   \code{NULL} uses the slope of \code{lm(LogFoldChange ~ Duration)}; a timepoint
#'   whose log-fold-change is infinite (a readout of 0) is then left out, with a warning.
#'
#' @return A \code{data.table} with one row per
#'   \code{(CellLine, Drug, Concentration, partner slots, period)} — controls
#'   included — holding \code{GrowthRate} (doublings/day), \code{sd_GrowthRate}
#'   across replicate wells, \code{rate_0} (the control baseline pooled over all
#'   plates, \code{NA} for periods mapped to \code{"None"} and when no control rows
#'   are present), \code{NormalizedGrowthRate} with \code{sd_NormalizedGrowthRate}
#'   across replicate wells, and \code{normalization_type}.  All of these
#'   columns are always present, whatever the normalization map or the
#'   availability of controls.  \code{NormalizedGrowthRate} is \code{NA} where
#'   the control baseline is not meaningfully positive: such a denominator
#'   either inverts the sign of the ratio (when negative) or leaves it undefined
#'   (when zero, within fitting tolerance) rather than scaling it, so no
#'   meaningful normalized rate exists.  A warning names the cell line and
#'   period.
#'
#' @examples
#' \dontrun{
#' periods <- list(early = c(0, 48), late = c(48, 96))
#' norm_map <- c(early = "None", late = "early")
#' growth_dt <- compute_growth_rates(se_tc, periods, norm_map)
#'
#' # Stage 2 with any custom fit function:
#' se_fit <- gDRutils::apply_fit(
#'   growth_rates_to_se(growth_dt),
#'   fit_fn = my_fit_fn,
#'   data_type = "time-course-metrics",
#'   output_assay = "Metrics",
#'   merge = "replace",
#'   fit_source = "custom"
#' )
#' }
#'
#' @seealso \code{\link{growth_rates_to_se}}, \code{\link{fit_SE.timecourse}},
#'   \code{\link{apply_fit}}
#'
#' @keywords runDrugResponseProcessingPipeline
#' @export
compute_growth_rates <- function(se,
                                 periods,
                                 normalization_map,
                                 lfc_assay = NULL,
                                 rate_fn = NULL) {

  checkmate::assert_class(se, "SummarizedExperiment")
  gDRutils::local_SE_identifiers(se)
  .assert_periods(periods)
  checkmate::assert_character(normalization_map, min.len = 1L, names = "named",
                              any.missing = FALSE)
  # Both directions: a period absent from the map would get no normalization
  # target and its rows would silently drop out of the output.
  checkmate::assert_set_equal(names(normalization_map), names(periods))
  # Every target must be either "None" or an existing period.
  checkmate::assert_subset(unname(normalization_map), c("None", names(periods)))
  checkmate::assert_string(lfc_assay, null.ok = TRUE)
  checkmate::assert_function(rate_fn, null.ok = TRUE)

  if (is.null(lfc_assay)) {
    lfc_assay <- gDRutils::get_fit_profile("time-course")$input_assay
  }
  gDRutils::validate_se_assay_name(se, lfc_assay)

  if (!"early" %in% names(periods)) {
    stop("'periods' must contain at least an 'early' entry.")
  }

  growth_dt <- .compute_growth_rates(se, periods, normalization_map, lfc_assay, rate_fn)

  if (NROW(growth_dt) == 0L) {
    stop("compute_growth_rates: no growth rates could be computed - check that 'periods' ",
         "overlap the durations present in the '", lfc_assay, "' assay.")
  }

  # Describe stage 1 for the provenance: growth_rates_to_se() records it, since
  # the growth rates cannot be recomputed from the SE it returns.
  if (is.null(rate_fn)) {
    rate_fn <- .default_rate_fn(gDRutils::get_env_identifiers("duration"), lfc_assay)
  }
  data.table::setattr(growth_dt, "growth_rates_step", list(
    settings = list(periods = periods, normalization_map = normalization_map, lfc_assay = lfc_assay),
    fns = list(rate_fn = rate_fn)
  ))

  growth_dt
}


#' Convert a growth rate table into the stage 2 SummarizedExperiment
#'
#' Builds the \code{GrowthRates} SummarizedExperiment consumed by
#' \code{\link{apply_fit}} with \code{data_type = "time-course-metrics"}: rows
#' are \code{(Drug, partner drug/concentration slots, CellLine)} — so every
#' combination arm is fitted as its own dose-response curve — and columns are
#' the period names.  Control and zero-concentration rows are dropped, since
#' they carry no dose-response information.
#'
#' @param growth_dt \code{data.table}; output of
#'   \code{\link{compute_growth_rates}}.
#'
#' @return A \code{SummarizedExperiment} with a \code{GrowthRates} assay holding
#'   \code{Concentration}, the partner concentrations,
#'   \code{NormalizedGrowthRate} and \code{normalization_type} per cell.
#'
#' @examples
#' \dontrun{
#' growth_dt <- compute_growth_rates(se_tc, periods, norm_map)
#' se_gr <- growth_rates_to_se(growth_dt)
#' }
#'
#' @seealso \code{\link{compute_growth_rates}}, \code{\link{fit_SE.timecourse}}
#'
#' @keywords runDrugResponseProcessingPipeline
#' @export
growth_rates_to_se <- function(growth_dt) {
  checkmate::assert_data_table(growth_dt, min.rows = 1L)
  se <- .growth_dt_to_se(growth_dt)
  # present when growth_dt comes straight from compute_growth_rates()
  step <- attr(growth_dt, "growth_rates_step")
  if (!is.null(step)) {
    se <- gDRutils::record_processing_step(
      se, "growth_rates", settings = step$settings, fns = step$fns
    )
  }
  se
}


####
# Internal helpers
####

#' Default growth-rate estimator: slope of lm(LogFoldChange ~ Duration)
#'
#' @param dur_col string; duration column name.
#' @param lfc_col string; log-fold-change column name.
#' @return function taking a \code{data.table} and returning doublings per day.
#' @keywords internal
#' @noRd
.default_rate_fn <- function(dur_col, lfc_col) {
  # The closure keeps only the two column names: they are plain data, so the
  # fit provenance can store them. A formula built here would carry its
  # environment along and could not be stored.
  rate_fn <- function(dt) {
    if (NROW(dt) < 2L) {
      NA_real_
    } else {
      # the slope is in doublings per hour; downstream works in doublings per day
      lm_formula <- stats::as.formula(paste(lfc_col, "~", dur_col))
      unname(stats::coef(stats::lm(lm_formula, data = dt))[2L]) * 24
    }
  }
  gDRutils::set_fit_fn_info(
    rate_fn,
    model = "linear growth rate",
    description = sprintf(
      "Slope of lm(%s ~ %s) per well and time window, in doublings per day.", lfc_col, dur_col
    )
  )
}


#' Resolve partner drug/concentration column names present in a data object
#'
#' Queries \code{gDRutils::get_env_identifiers()} for slots 2 and 3 and
#' returns only those that actually appear in \code{names(x)}.
#'
#' @param x named object (\code{data.table}, \code{data.frame}, etc.) whose
#'   column names are tested for presence.
#' @return list with elements \code{drug} and \code{conc}, each a character
#'   vector of resolved column names present in \code{x}.
#' @keywords internal
#' @noRd
.resolve_partner_cols <- function(x) {
  ids_drug <- c("drug_name2", "drug_name3")
  ids_conc <- c("concentration2", "concentration3")
  drug_cols <- unlist(lapply(ids_drug,
    function(k) tryCatch(gDRutils::get_env_identifiers(k), error = function(e) NULL)))
  conc_cols <- unlist(lapply(ids_conc,
    function(k) tryCatch(gDRutils::get_env_identifiers(k), error = function(e) NULL)))
  list(
    drug = intersect(drug_cols, names(x)),
    conc = intersect(conc_cols, names(x))
  )
}


#' Validate a named list of time windows
#'
#' Every entry must be a finite numeric pair with \code{start < end}.  Kept next
#' to \code{\link{.in_period}} so that the rule for what counts as a valid window
#' cannot drift between the functions that consume one.
#'
#' @param periods named list of two-element numeric windows.
#' @return \code{NULL}, invisibly; called for the assertions.
#' @keywords internal
#' @noRd
.assert_periods <- function(periods) {
  checkmate::assert_list(periods, min.len = 1L, types = "numeric", names = "named")
  invisible(lapply(names(periods), function(period_name) {
    window <- periods[[period_name]]
    checkmate::assert_numeric(window, len = 2L, any.missing = FALSE, finite = TRUE,
                              .var.name = sprintf("periods[['%s']]", period_name))
    checkmate::assert_true(window[1L] < window[2L])
  }))
}


#' Test which durations fall inside a time window
#'
#' Windows are half-open \code{[start, end)}: a timepoint on the boundary
#' between two contiguous windows belongs to the later one, and \code{t = 0} is
#' not dropped.  Kept as a single definition so that everything reporting on a
#' window agrees with what was actually fitted.
#'
#' @param duration numeric vector of measurement times.
#' @param window numeric of length 2, the window bounds.
#' @return logical vector, \code{TRUE} where \code{duration} is inside.
#' @keywords internal
#' @noRd
.in_period <- function(duration, window) {
  duration >= window[1L] & duration < window[2L]
}


#' List the measurement timepoints entering each growth-rate window
#'
#' Reports which durations actually go into the fit for every period, so that a
#' report or a log can state the measurements it used rather than only the
#' window bounds.  The bounds alone are ambiguous: whether a timepoint sitting
#' exactly on a boundary is included depends on the window convention, and a
#' window may silently contain far fewer points than intended.
#'
#' Uses the same half-open \code{[start, end)} rule as
#' \code{\link{compute_growth_rates}}, so the answer always matches what was
#' fitted.
#'
#' @param se \code{SummarizedExperiment} with \code{lfc_assay}.
#' @param periods named list of two-element numeric windows, as passed to
#'   \code{\link{compute_growth_rates}}.
#' @param lfc_assay string; assay to read durations from. \code{NULL} uses the
#'   default input assay of the \code{"time-course"} fit profile.
#'
#' @return \code{data.table} with one row per period: \code{period},
#'   \code{window} (the bounds as \code{"start - end"}), \code{n} (number of
#'   distinct timepoints) and \code{timepoints} (those timepoints, sorted,
#'   comma-separated).  Periods matching no measurement yield \code{n = 0}.
#'
#'   \code{timepoints} is the union of the durations present anywhere in
#'   \code{se}, not a per-plate or per-well listing.  On a uniform sampling grid
#'   the two coincide; if plates were read on different schedules, a duration
#'   contributed by only one barcode still appears here, and \code{n} is
#'   therefore an upper bound on what any single well contributed to the fit.
#'
#' @examples
#' \dontrun{
#' get_period_timepoints(se_tc, list(early = c(44, 92), late = c(92, 140)))
#' }
#'
#' @seealso \code{\link{compute_growth_rates}}, \code{\link{fit_SE.timecourse}}
#'
#' @keywords runDrugResponseProcessingPipeline
#' @export
get_period_timepoints <- function(se, periods, lfc_assay = NULL) {
  checkmate::assert_class(se, "SummarizedExperiment")
  gDRutils::local_SE_identifiers(se)
  .assert_periods(periods)
  checkmate::assert_string(lfc_assay, null.ok = TRUE)

  if (is.null(lfc_assay)) {
    lfc_assay <- gDRutils::get_fit_profile("time-course")$input_assay
  }
  gDRutils::validate_se_assay_name(se, lfc_assay)

  all_data <- gDRutils::convert_se_assay_to_dt(se, lfc_assay)
  data.table::setDT(all_data)
  durations <- sort(unique(all_data[[gDRutils::get_env_identifiers("duration")]]))

  data.table::rbindlist(lapply(names(periods), function(period_name) {
    window <- as.numeric(periods[[period_name]])
    inside <- durations[.in_period(durations, window)]
    data.table::data.table(
      period = period_name,
      window = paste(window, collapse = " - "),
      n = length(inside),
      timepoints = toString(inside)
    )
  }))
}


#' Compute per-period growth rates from a LogFoldChange SE
#'
#' For each \code{(Barcode, WellRow, WellColumn)} within each half-open time
#' window defined in \code{periods}, applies \code{rate_fn} and collects the
#' resulting growth rate (doublings / day).  Rates are then:
#' \enumerate{
#'   \item Aggregated (mean ± sd) per
#'     \code{(CellLineName, DrugName, Concentration, partner slots, period)}.
#'   \item DMSO-normalised according to \code{normalization_map}.
#' }
#'
#' @param se \code{SummarizedExperiment} with \code{lfc_assay}.
#' @param periods named list; see \code{\link{fit_SE.timecourse}}.
#' @param normalization_map named character; see \code{\link{fit_SE.timecourse}}.
#' @param lfc_assay string; assay name.
#' @param rate_fn function or \code{NULL}; see \code{\link{compute_growth_rates}}.
#' @return \code{data.table} with columns:
#'   \code{CellLineName}, \code{DrugName}, \code{Concentration},
#'   \code{period}, \code{GrowthRate}, \code{sd_GrowthRate},
#'   \code{NormalizedGrowthRate}, \code{sd_NormalizedGrowthRate},
#'   \code{normalization_type}.
#' @keywords internal
#' @noRd
.compute_growth_rates <- function(se, periods, normalization_map, lfc_assay,
                                  rate_fn = NULL) {

  all_data <- gDRutils::convert_se_assay_to_dt(se, lfc_assay)
  data.table::setDT(all_data)

  dur_col <- gDRutils::get_env_identifiers("duration")
  conc_col <- gDRutils::get_env_identifiers("concentration")
  cl_col <- gDRutils::get_env_identifiers("cellline_name")
  drug_col <- gDRutils::get_env_identifiers("drug_name")

  default_rate <- is.null(rate_fn)
  if (default_rate) {
    # convert_se_assay_to_dt() names the value column after the assay, so the assay name doubles
    # as the column name here. Assert it rather than letting lm() fail on a missing object.
    if (!lfc_assay %in% names(all_data)) {
      stop(sprintf(
        paste("The '%s' assay does not provide a column of the same name, so the default rate",
              "function cannot be built; pass an explicit 'rate_fn'."),
        lfc_assay
      ))
    }
    rate_fn <- .default_rate_fn(dur_col, lfc_assay)
  }

  # Partner drug/conc identifiers for all slots (2, 3, ...).
  # Include every slot present in the data so that doublet (DrugName3=vehicle)
  # and triplet (DrugName3=RealDrug) combos are treated as distinct treatments
  # and not pooled together in the per-well fit or replicate aggregation.
  partner_cols <- .resolve_partner_cols(all_data)
  partner_drug_cols <- partner_cols$drug
  partner_conc_cols <- partner_cols$conc

  # Well-level keys for rate_fn grouping.
  # Include all partner drug/conc slots so SA and every combo arm
  # (doublet vs triplet, different partner concentrations) stay separate.
  barcode_col <- gDRutils::get_env_identifiers("barcode")[1L]
  well_cols <- gDRutils::get_env_identifiers("well_position")
  rate_by <- intersect(
    c(barcode_col, well_cols, cl_col, drug_col, conc_col,
      partner_drug_cols, partner_conc_cols),
    names(all_data)
  )

  # --- Stage 1a: per-well growth rate per period ---
  if (default_rate) {
    # lm() stops on an infinite LogFoldChange (a readout of 0)
    all_data <- .drop_infinite_lfc(
      all_data, lfc_assay, dur_col, periods,
      intersect(barcode_col, names(all_data)), intersect(well_cols, names(all_data))
    )
  }
  all_rates <- .well_rates_by_window(all_data, periods, rate_fn, dur_col, rate_by)

  if (NROW(all_rates) == 0L) return(data.table::data.table())

  checkmate::assert_numeric(all_rates$rate, .var.name = "value returned by 'rate_fn'")
  if (anyDuplicated(all_rates, by = c(rate_by, "period")) > 0L) {
    stop("'rate_fn' must return a single growth rate per well and time window.")
  }

  # --- Stage 1b: aggregate replicates ---
  # Include all partner drug/conc slots so each combo arm aggregates separately
  agg_by <- intersect(
    c(cl_col, drug_col, conc_col, partner_drug_cols, partner_conc_cols, "period"),
    names(all_rates)
  )
  av_rates <- all_rates[,
    .(GrowthRate = mean(rate, na.rm = TRUE),
      sd_GrowthRate = stats::sd(rate, na.rm = TRUE)),
    by = agg_by
  ]

  # --- Stage 1c: DMSO normalization ---
  # A row is DMSO/vehicle only when DrugName is a control tag AND either
  # Concentration == 0 or both partner slots are also absent/zero.
  # untreated_tag = c("vehicle", "untreated") by default — the canonical list of
  # control drug name values in gDRutils; no need to hardcode "DMSO"/"vehicle".
  untreated_tag <- gDRutils::get_env_identifiers("untreated_tag")
  is_control <- function(dt) {
    is_primary_ctrl <- dt[[drug_col]] %in% untreated_tag | dt[[conc_col]] == 0
    # Exclude rows that have any real partner drug in any slot (doublet or triplet)
    has_partner <- if (length(partner_drug_cols) == 0L) {
      rep(FALSE, NROW(dt))
    } else {
      Reduce("|", lapply(partner_drug_cols, function(dc) {
        !is.na(dt[[dc]]) & !dt[[dc]] %in% untreated_tag
      }))
    }
    is_primary_ctrl & !has_partner
  }

  # One baseline per (CellLine, period): combo layouts hold several control rows
  # per cell line (different partner slots/concentrations), which would turn the
  # merge below into a many-to-many join and duplicate NormalizedGrowthRate.
  dmso_baselines <- av_rates[is_control(av_rates),
    .(rate_0 = mean(GrowthRate, na.rm = TRUE)),
    by = c(cl_col, "period")
  ]

  if (NROW(dmso_baselines) == 0L) {
    warning(".compute_growth_rates: no DMSO/vehicle rows found; NormalizedGrowthRate will be NA.")
    # rate_0 is part of the documented output, so it must be present on every
    # path - callers should not have to guard against a missing column.
    av_rates[, rate_0 := NA_real_]
    av_rates[, NormalizedGrowthRate := NA_real_]
    av_rates[, sd_NormalizedGrowthRate := NA_real_]
    av_rates[, normalization_type := "NGR"]
    return(av_rates)
  }

  # Apply normalization_map.
  # "None" → NormalizedGrowthRate = GrowthRate (raw doublings/day, no DMSO division).
  # Any other value (e.g. "early") → each well is divided by the DMSO rate of its own
  # plate in the reference period, then averaged. Plates dosed on different days can
  # grow at very different rates, and a pooled control turns that into the error bar.
  norm_dt <- data.table::data.table(
    period = names(normalization_map),
    norm_target = unname(normalization_map)
  )
  av_rates <- merge(av_rates, norm_dt, by = "period", all.x = TRUE)
  needs_norm <- av_rates$norm_target != "None"

  if (any(needs_norm, na.rm = TRUE)) {
    pooled <- data.table::setnames(data.table::copy(dmso_baselines), "period", "norm_target")
    av_norm <- merge(av_rates[needs_norm == TRUE], pooled, by = c(cl_col, "norm_target"),
                     all.x = TRUE)
    ngr <- .normalize_wells(all_rates, is_control(all_rates), norm_dt, pooled,
                            cl_col, barcode_col, agg_by)
    av_norm <- merge(av_norm, ngr, by = agg_by, all.x = TRUE)
    av_rates <- data.table::rbindlist(
      list(
        av_norm,
        av_rates[needs_norm == FALSE][, `:=`(NormalizedGrowthRate = GrowthRate,
                                             sd_NormalizedGrowthRate = sd_GrowthRate,
                                             rate_0 = NA_real_)]
      ),
      fill = TRUE
    )
  } else {
    # All periods are "None" — keep raw growth rate
    av_rates[, NormalizedGrowthRate := GrowthRate]
    av_rates[, sd_NormalizedGrowthRate := sd_GrowthRate]
    av_rates[, rate_0 := NA_real_]
  }

  # normalization_type = "NGR" (NormalizedGrowthRate) — not to be confused with
  # single-agent "GR" (GR value from gDRutils). Time-course has no RV/GR split.
  av_rates[, normalization_type := "NGR"]
  av_rates
}


#' Growth rate of every well in every time window
#'
#' Stage 1a of \code{.compute_growth_rates()}, also read by the time-course
#' normalization of \code{\link{normalize_SE}}, so that both give the same rate
#' for a well: \code{rate_fn} is applied to the rows of one well that fall in the
#' half-open window (\code{.in_period()}).
#'
#' @param all_data \code{data.table} with one row per well and time.
#' @param periods named list of two-element numeric windows.
#' @param rate_fn function taking the rows of one well in one window and returning
#'   one rate.
#' @param dur_col string; duration column of \code{all_data}.
#' @param rate_by character; columns that identify a well.
#' @return \code{data.table} with \code{rate_by}, \code{rate} and \code{period}; a
#'   window without any row of \code{all_data} adds none.
#' @keywords internal
#' @noRd
.well_rates_by_window <- function(all_data, periods, rate_fn, dur_col, rate_by) {
  data.table::rbindlist(lapply(names(periods), function(period_name) {
    cutoff <- as.numeric(periods[[period_name]])
    window <- all_data[.in_period(get(dur_col), cutoff)]
    if (NROW(window) == 0L) {
      return(data.table::data.table())
    }
    rates <- window[, .(rate = rate_fn(.SD)), by = rate_by]
    rates[, period := period_name]
    rates
  }))
}


#' Drop the frames of the windows whose LogFoldChange is infinite
#'
#' A readout of 0 has a \code{LogFoldChange} of \code{-Inf} (and a reading of 0 at
#' time 0 makes the later frames \code{Inf}), on which \code{lm()} of
#' \code{.default_rate_fn()} stops. Those frames are left out of the slope, with
#' one warning that names the plate and well and counts the frames; a well left
#' with fewer than two frames in a window has no rate (\code{NA}).
#'
#' @param dt \code{data.table} with one row per well and time.
#' @param lfc_col,dur_col names of the LogFoldChange and the duration columns.
#' @param periods named list of two-element numeric windows.
#' @param plate_cols,well_cols names of the plate and the well columns of \code{dt}.
#' @param n_shown integer; number of wells to name.
#' @return \code{dt} without the infinite frames of the windows.
#' @keywords internal
#' @noRd
.drop_infinite_lfc <- function(dt, lfc_col, dur_col, periods, plate_cols, well_cols, n_shown = 5L) {
  in_a_window <- Reduce(`|`, lapply(periods, function(w) .in_period(dt[[dur_col]], w)))
  infinite <- is.infinite(dt[[lfc_col]]) & in_a_window %in% TRUE
  if (!any(infinite)) {
    return(dt)
  }
  lost <- dt[infinite, list(n = .N), by = c(plate_cols, well_cols)]
  join <- function(cols, sep) {
    if (length(cols)) do.call(paste, c(lost[, cols, with = FALSE], sep = sep)) else "-"
  }
  detail <- sprintf("plate '%s', well '%s': %d frame(s)", join(plate_cols, "/"), join(well_cols, ""), lost$n)
  more <- if (length(detail) > n_shown) sprintf(" and %d more", length(detail) - n_shown) else ""
  warning(
    sprintf("the LogFoldChange is infinite (a readout of 0), the slope leaves the frame out (%d well(s)): %s%s",
            length(detail), toString(utils::head(detail, n_shown)), more),
    call. = FALSE
  )
  dt[!infinite]
}


#' Mean control rate of every plate and cell line in every time window
#'
#' The control baseline of \code{.normalize_wells()}, also read by the time-course
#' normalization of \code{\link{normalize_SE}}: the rates of the control wells are
#' averaged per control arm first, then over the arms, so that one plate gives
#' the pooled ratio whatever the number of wells in each arm.
#'
#' @param all_rates \code{data.table}; per-well rates with a \code{period} column.
#' @param ctrl logical; which rows of \code{all_rates} are controls.
#' @param agg_by character; columns that define a treatment arm and period.
#' @param cl_col,plate_col character; cell line and plate columns (\code{plate_col}
#'   may be empty).
#' @return \code{data.table} with \code{cl_col}, \code{plate_col}, \code{period} and
#'   \code{rate_0_plate}.
#' @keywords internal
#' @noRd
.plate_baseline_rates <- function(all_rates, ctrl, agg_by, cl_col, plate_col) {
  # Averaged per control arm first, as the pooled baseline is, so that one plate gives the
  # pooled ratio whatever the number of wells in each arm.
  plate_arms <- all_rates[ctrl, .(rate = mean(rate, na.rm = TRUE)), by = c(agg_by, plate_col)]
  plate_arms[,
    .(rate_0_plate = mean(rate, na.rm = TRUE)),
    by = c(cl_col, plate_col, "period")
  ]
}


#' Normalise per-well growth rates to the control of the same plate
#'
#' Divides every well by the control rate of its own plate and cell line in the
#' reference period - the mean over control arms, as in the pooled baseline - then
#' averages per treatment arm. A plate with no control of its own falls back to
#' the pooled baseline, with a warning.
#'
#' @param all_rates \code{data.table}; per-well rates with a \code{period} column.
#' @param ctrl logical; which rows of \code{all_rates} are controls.
#' @param norm_dt \code{data.table} with \code{period} and \code{norm_target}.
#' @param pooled \code{data.table}; pooled baselines with \code{norm_target} and
#'   \code{rate_0}.
#' @param cl_col,barcode_col string; cell line and plate identifiers.
#' @param agg_by character; columns that define a treatment arm and period.
#' @return \code{data.table} with \code{agg_by}, \code{NormalizedGrowthRate} and
#'   \code{sd_NormalizedGrowthRate}.
#' @keywords internal
#' @noRd
.normalize_wells <- function(all_rates, ctrl, norm_dt, pooled, cl_col, barcode_col, agg_by) {
  plate_col <- intersect(barcode_col, names(all_rates))
  plate_baselines <- .plate_baseline_rates(all_rates, ctrl, agg_by, cl_col, plate_col)
  data.table::setnames(plate_baselines, "period", "norm_target")

  wells <- merge(all_rates, norm_dt[norm_target != "None"], by = "period")
  wells <- merge(wells, plate_baselines, by = c(cl_col, plate_col, "norm_target"), all.x = TRUE)
  wells <- merge(wells, pooled, by = c(cl_col, "norm_target"), all.x = TRUE)

  no_plate_ctrl <- is.na(wells$rate_0_plate) & !is.na(wells$rate_0)
  if (any(no_plate_ctrl)) {
    offenders <- unique(wells[no_plate_ctrl, c(cl_col, plate_col), with = FALSE])
    warning(sprintf(
      "No usable control on the same plate for %s; those wells are normalised to the pooled control.",
      toString(do.call(paste, c(offenders, sep = " on ")))
    ))
  }
  wells[, base := data.table::fifelse(is.na(rate_0_plate), rate_0, rate_0_plate)]

  # A control rate that is not positive is not a valid denominator: dividing by it inverts the
  # sign of the ratio (base < 0) or leaves it undefined (base == 0) rather than scaling it.
  # Set NA per (cell line, period) - not fatal, as other lines of the same run usually fit fine.
  # The comparison carries a tolerance because a plateaued control never fits to exactly zero:
  # lm() on a flat window returns a slope of order 1e-16, which is positive and would divide a
  # healthy treated rate into ~1e15. Note a small but genuinely positive control rate still
  # inflates the ratio without a sign flip; catching that needs the control's own peak rate,
  # which this function does not see.
  unusable <- !is.na(wells$base) & wells$base <= sqrt(.Machine$double.eps)
  if (any(unusable)) {
    offenders <- unique(wells[unusable, c(cl_col, "period"), with = FALSE])
    warning(sprintf(
      paste("The control growth rate is not positive for %s, so NormalizedGrowthRate is NA",
            "there; the window does not capture growth of the untreated arm."),
      toString(sprintf("'%s' in period '%s'", offenders[[cl_col]], offenders[["period"]]))
    ))
  }
  wells[, ngr := rate / base]
  wells[unusable, ngr := NA_real_]

  wells[, .(NormalizedGrowthRate = if (all(is.na(ngr))) NA_real_ else mean(ngr, na.rm = TRUE),
            sd_NormalizedGrowthRate = stats::sd(ngr, na.rm = TRUE)),
        by = agg_by]
}


#' Convert growth rate data.table to a period-level SummarizedExperiment
#'
#' Builds a thin SE where rows = (Drug, CellLine) and columns = period,
#' with a \code{"GrowthRates"} BumpyMatrix assay containing
#' \code{Concentration}, \code{NormalizedGrowthRate}, and
#' \code{normalization_type} per cell.  This SE is the input to
#' \code{\link{apply_fit}} in stage 2 of \code{\link{fit_SE.timecourse}}.
#'
#' @param growth_dt \code{data.table}; output of \code{.compute_growth_rates}.
#' @return \code{SummarizedExperiment}.
#' @keywords internal
#' @noRd
.growth_dt_to_se <- function(growth_dt) {

  cl_col <- gDRutils::get_env_identifiers("cellline_name")
  drug_col <- gDRutils::get_env_identifiers("drug_name")
  conc_col <- gDRutils::get_env_identifiers("concentration")

  # Resolve all partner drug/conc slots (2, 3, ...) that exist in the data
  partner_cols <- .resolve_partner_cols(growth_dt)
  partner_drug_cols <- partner_cols$drug
  partner_conc_cols <- partner_cols$conc

  # Exclude control (vehicle/untreated) and zero-concentration rows from fitting
  conc_gt0 <- growth_dt[[conc_col]] > 0
  drug_not_ctrl <- !growth_dt[[drug_col]] %in%
    gDRutils::get_env_identifiers("untreated_tag")
  fit_dt <- growth_dt[conc_gt0 & drug_not_ctrl]

  if (NROW(fit_dt) == 0L) {
    stop(".growth_dt_to_se: no treated rows with Concentration > 0 remain after filtering.")
  }

  # row key: DrugName | all_partner_drugs | all_partner_concs | CellLineName
  # Includes all slots (2, 3, ...) so that:
  #   SA            (DrugName2=vehicle, DrugName3=vehicle)      → own row
  #   doublet        (DrugName2=DrugB,   DrugName3=vehicle)      → own row
  #   triplet        (DrugName2=DrugB,   DrugName3=DrugC)        → own row
  #   doublet @ 0.4µM vs 0.8µM partner conc                     → two separate rows
  key_parts <- intersect(
    c(drug_col, partner_drug_cols, partner_conc_cols, cl_col),
    names(fit_dt)
  )

  # Numeric key parts are formatted to 4 significant figures, which assumes partner
  # concentrations on a dose ladder are separated by more than that. Two concentrations differing
  # only beyond the 4th significant figure would share a key and be pooled into one row.
  fit_dt[, row := do.call(paste, c(
    lapply(key_parts, function(k) {
      v <- fit_dt[[k]]
      if (is.numeric(v)) sprintf("%.4g", v) else as.character(v)
    }),
    sep = "|"
  ))]
  fit_dt[, column := period]

  # Assay columns: primary + all partner concentrations + response + label
  assay_cols <- intersect(
    c(conc_col, partner_conc_cols, "NormalizedGrowthRate", "normalization_type"),
    names(fit_dt)
  )
  assay_dt <- fit_dt[, assay_cols, with = FALSE]

  bm <- BumpyMatrix::splitAsBumpyMatrix(
    assay_dt,
    row = fit_dt$row,
    col = fit_dt$column
  )

  SummarizedExperiment::SummarizedExperiment(
    assays = list(GrowthRates = bm)
  )
}
