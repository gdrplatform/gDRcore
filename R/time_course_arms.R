####
# The fit of a time-course SE: the standard fit and the arms of the combinations
#
# Time-course data are fitted like the other types: apply_fit() with the first fit profile
# of the experiment type (one curve per row, cell line, normalization type and window) and
# the same fit function and solver. The one thing that a row cannot do is the upper asymptote
# of a combination arm.
#
# A combination arm A + B at concentration c is a row of the SE of its own (rowData holds the
# partner and its concentration; the series is the concentration of A). Its curve starts where
# the partner alone is: the response of B at c, of the same cell line, normalization type and
# window. The end-point combinations hold that point in the cell of the matrix (A = 0) and fix
# the upper asymptote x_0 at it; a row of the SE cannot look at another row, so the arm rows are
# fitted again with x_0 at the response of the partner-alone row, read from the Averaged assay.
# create_SE() keeps the slots of time-course input, so the partner alone is either a series of
# its own (B in the first slot) or the vehicle with B at c in the second slot; a row with the
# vehicle in the first slot is never an arm.
#
# The rows without a partner (single agents) keep x_0 = 1 of the standard fit. An arm without a
# partner-alone row at its concentration has no reference: its upper asymptote is fitted
# (x_0 = NA, as the combination fits do when the reference is missing), with a warning. Arms
# with a third drug are not handled: they keep the standard fit. A row without a concentration
# above 0 (the vehicle) has no curve to fit: it has no Metrics.
####

#' The combination arms of a time-course SE and their partner-alone rows
#'
#' @param se time-course \code{SummarizedExperiment}.
#' @return \code{data.table} with the \code{row} of each arm, its \code{partner_conc},
#' its \code{partner} drug, the \code{ref_row} of the row of the partner alone (\code{NA}
#' where there is none) and \code{ref_conc}, the concentration of the partner in that row when
#' it is stored in the second slot (\code{NA} when it is a series of its own), or \code{NULL}
#' when the SE has no arm.
#' @keywords internal
#' @noRd
.time_course_arms <- function(se) {
  ids <- function(k) gDRutils::get_SE_identifiers(se, k, simplify = TRUE)
  rd <- data.table::as.data.table(SummarizedExperiment::rowData(se))
  rd[, row := rownames(se)]
  drug1 <- ids("drug_name")
  drug2 <- ids("drug_name2")
  conc2 <- ids("concentration2")
  drug3 <- ids("drug_name3")
  if (!all(c(drug1, drug2, conc2) %in% names(rd))) {
    return(NULL)
  }
  tags <- gDRutils::get_env_identifiers("untreated_tag")
  real <- function(x) !is.na(x) & !(x %in% tags)
  third <- if (drug3 %in% names(rd)) real(rd[[drug3]]) else rep(FALSE, NROW(rd))
  real1 <- real(rd[[drug1]])
  real2 <- real(rd[[drug2]])
  with_conc2 <- !is.na(rd[[conc2]]) & rd[[conc2]] > 0
  # time-course data keep the slots of the input (create_SE() does not swap them), so a
  # partner alone can also be stored as the vehicle with the partner in the second slot
  is_arm <- real1 & real2 & with_conc2 & !third
  if (!any(is_arm)) {
    return(NULL)
  }
  arms <- rd[is_arm, list(row, partner = get(drug2), partner_conc = get(conc2))]

  # the partner alone as a series of its own (first slot): its response at the concentration
  # of the arm is read along the series
  alone <- rd[!real2 & !third & real1, list(ref_row = row, partner = get(drug1))]
  alone <- alone[!duplicated(partner)]
  arms <- merge(arms, alone, by = "partner", all.x = TRUE, sort = FALSE)
  arms[, ref_conc := NA_real_]

  # else the partner alone in the second slot: one row for each concentration, at the
  # concentration of the arm
  alone2 <- rd[!real1 & real2 & with_conc2 & !third,
               list(partner = get(drug2), conc_key = signif(get(conc2), 10), ref_row2 = row)]
  alone2 <- alone2[!duplicated(alone2[, c("partner", "conc_key")])]
  if (NROW(alone2) > 0L) {
    arms[, conc_key := signif(partner_conc, 10)]
    arms[alone2, ref_row2 := i.ref_row2, on = c("partner", "conc_key")]
    arms[is.na(ref_row) & !is.na(ref_row2), `:=`(ref_row = ref_row2, ref_conc = partner_conc)]
    arms[, c("conc_key", "ref_row2") := NULL]
  }
  arms[]
}


#' The Metrics rows of the combination arms, with the partner alone as upper asymptote
#'
#' @param avg \code{data.table} of the \code{Averaged} assay with \code{row} and
#' \code{column}.
#' @param arms \code{data.table} from \code{.time_course_arms()}.
#' @param fit_fn,fit_args the fit function and its arguments of the standard fit.
#' @param curve_type character vector; the normalization types fitted.
#' @param slicing_cols character vector; the columns that slice a cell.
#' @param conc string; the concentration column.
#' @return \code{data.table} of Metrics rows with \code{row}, \code{column} and the slicing
#' columns, or \code{NULL}.
#' @keywords internal
#' @noRd
.fit_time_course_arm_rows <- function(avg, arms, fit_fn, fit_args, curve_type, slicing_cols, conc) {
  by_slice <- intersect(slicing_cols, names(avg))

  # the response of the partner alone, by cell line, slice and concentration
  ref <- avg[row %in% arms$ref_row, c("row", "column", by_slice, conc, "x"), with = FALSE]
  data.table::setnames(ref, c("row", "x"), c("ref_row", "x_0"))
  ref[, conc_key := signif(get(conc), 10)]
  # a partner alone in the second slot has the partner at the concentration of its row
  in_slot2 <- unique(arms[!is.na(ref_conc), c("ref_row", "ref_conc")])
  ref[in_slot2, conc_key := signif(i.ref_conc, 10), on = "ref_row"]
  ref <- ref[!duplicated(ref[, c("ref_row", "column", by_slice, "conc_key"), with = FALSE])]

  cells <- avg[row %in% arms$row & normalization_type %in% curve_type]
  cells <- merge(cells, arms[, c("row", "ref_row", "partner_conc")], by = "row", sort = FALSE)
  cells[, conc_key := signif(partner_conc, 10)]
  slices <- split(cells, by = c("row", "column", by_slice), drop = TRUE)
  if (length(slices) == 0L) {
    return(NULL)
  }
  index <- data.table::rbindlist(lapply(slices, function(s) {
    s[1L, c("row", "column", by_slice, "ref_row", "conc_key"), with = FALSE]
  }))
  index[, x_0 := ref[index, x_0, on = c("ref_row", "column", by_slice, "conc_key")]]
  index[is.nan(x_0), x_0 := NA_real_]

  no_reference <- unique(index[is.na(x_0), row])
  if (length(no_reference) > 0L) {
    warning(sprintf(paste("no response of the partner alone at its concentration for the arm(s) %s,",
                          "so their upper asymptote is fitted"), toString(no_reference)),
            call. = FALSE)
  }

  helper_cols <- c("row", "column", "ref_row", "partner_conc", "conc_key")
  data.table::rbindlist(lapply(seq_along(slices), function(k) {
    s <- slices[[k]]
    res <- tryCatch(
      data.table::as.data.table(as.list(do.call(
        fit_fn,
        c(list(s[, setdiff(names(s), helper_cols), with = FALSE]),
          utils::modifyList(fit_args, list(x_0 = index$x_0[k])))
      ))),
      error = function(e) {
        warning(sprintf("the fit of the arm '%s' failed (%s): %s", index$row[k],
                        toString(unlist(index[k, by_slice, with = FALSE])), conditionMessage(e)),
                call. = FALSE)
        NULL
      }
    )
    if (is.null(res)) {
      return(NULL)
    }
    for (col in by_slice) {
      if (!col %in% names(res)) data.table::set(res, j = col, value = s[[col]][1L])
    }
    data.table::set(res, j = c("row", "column"), value = list(index$row[k], index$column[k]))
    res
  }), fill = TRUE)
}


#' Fit a time-course SE: the profile fit and the arms of the combinations
#'
#' The fit of \code{\link{fit_SE}} for time-course data. \code{\link[gDRutils]{apply_fit}}
#' fits the \code{Averaged} assay with the first fit profile of the experiment type
#' (the curves of every normalization type and window), then the rows that are combination
#' arms are fitted again with \code{x_0} fixed at the response of the partner-alone row of the
#' same cell line, normalization type and window (see the file header), and the rows without a
#' concentration above 0 are left without Metrics. It is a function of the whole SE, so that
#' one recipe describes the rows and \code{gDRutils::refit_from_provenance()} can run it
#' again.
#'
#' @param se time-course \code{SummarizedExperiment} with the \code{Averaged} assay.
#' @param fit_fn,fit_args the fit function and its arguments.
#' @param averaged_assay,metrics_assay names of the assays.
#' @param curve_type character vector; the normalization types fitted.
#' @return \code{se} with the \code{Metrics} assay.
#' @keywords internal
#' @noRd
.fit_time_course <- function(se, fit_fn, fit_args, averaged_assay, metrics_assay, curve_type) {
  fit_source <- "gDR"
  profile <- gDRutils::get_experiment_type(
    gDRutils::get_supported_experiments("time-course")
  )$fit_profiles[[1L]]
  se <- gDRutils::apply_fit(
    se = se,
    fit_fn = fit_fn,
    data_type = profile,
    slicing_values = curve_type,
    input_assay = averaged_assay,
    output_assay = metrics_assay,
    merge = "replace",
    on_error = "warn",
    fit_source = fit_source,
    fit_args = fit_args,
    native = TRUE
  )

  as_dt <- function(assay) {
    dt <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(
      SummarizedExperiment::assay(se, assay), row.field = "row", column.field = "column"
    ))
    for (col in names(dt)[vapply(dt, is.factor, logical(1))]) {
      data.table::set(dt, j = col, value = as.character(dt[[col]]))
    }
    dt
  }
  if (metrics_assay %in% SummarizedExperiment::assayNames(se)) {
    conc <- gDRutils::get_SE_identifiers(se, "concentration", simplify = TRUE)
    slicing_cols <- gDRutils::get_fit_profile(profile)$slicing_cols
    avg <- as_dt(averaged_assay)
    metrics <- as_dt(metrics_assay)

    # a cell without a concentration above 0 has no curve
    series <- avg[, list(has_series = any(get(conc) > 0, na.rm = TRUE)), by = c("row", "column")]
    no_series <- series[has_series == FALSE]
    metrics <- metrics[!no_series, on = c("row", "column")]

    # the arms: x_0 is the response of the partner alone
    arms <- .time_course_arms(se)
    can_fix_x_0 <- any(c("x_0", "...") %in% names(formals(fit_fn))) && !"x_0" %in% names(fit_args)
    if (!is.null(arms) && can_fix_x_0) {
      arm_rows <- .fit_time_course_arm_rows(avg, arms, fit_fn, fit_args, curve_type, slicing_cols, conc)
      if (NROW(arm_rows) > 0L) {
        data.table::set(arm_rows, j = "fit_source", value = fit_source)
      }
      metrics <- data.table::rbindlist(list(metrics[!(row %in% arms$row)], arm_rows), fill = TRUE)
    }
    # the rows stand for the recipe recorded below by their fit_source
    data.table::set(metrics, j = "fit_id", value = rep(NA_character_, NROW(metrics)))
    se <- gDRutils::persist_fit_assay(se, metrics, "replace", metrics_assay, "row", "column",
                                      c("fit_source", slicing_cols))
    se <- gDRutils::record_fit_provenance(
      se, metrics_assay, fit_source,
      fn = .fit_time_course,
      fit_args = list(fit_fn = fit_fn, fit_args = fit_args, averaged_assay = averaged_assay,
                      metrics_assay = metrics_assay, curve_type = curve_type),
      input_assay = averaged_assay,
      replace = TRUE
    )
  }
  se
}
