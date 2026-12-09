#' @keywords internal
fit_combo_codilutions <- function(measured,
                                  nested_identifiers,
                                  normalization_type,
                                  e_0 = 1,
                                  GR_0 = 1,
                                  fit_args = list()) {
  id <- nested_identifiers[1]
  id2 <- nested_identifiers[2]

  # Filter out all single-agents.
  single_agents <- measured[[id]] == 0 | measured[[id2]] == 0
  measured <- measured[!single_agents, , drop = FALSE]
  if (NROW(measured) < 4) {
    return(NULL)
  }

  # Filter only to what diagonals are valid for a fit (>4 points).
  measured$ratios <- gDRutils::round_concentration(
    measured[[id2]] / measured[[id]],
    ndigit = 1
  )
  ratios <- S4Vectors::split(measured, measured$ratios)
  keep <- unlist(lapply(ratios, function(x) {
    NROW(x) > 4
  }))
  valid <- ratios[keep]

  # a co-dilution pair follows the significance rule of the single agents and the co-treatment
  # series; the diagonals of a matrix keep their fit, as the isobolograms are computed from them
  force_fit <- !identical(.pair_layout(measured[[id]], measured[[id2]]), "codilution")

  fits <- vector("list", length(valid))
  for (i in seq_along(fits)) {
    fits[[i]] <- fit_codilution_series(
      valid[[i]],
      id,
      id2,
      e_0 = e_0,
      GR_0 = GR_0,
      normalization_type,
      fit_args = fit_args,
      force_fit = force_fit
    )
  }

  out <- data.table::rbindlist(fits)
  if (NROW(out) == 0) {
    out <- NULL
  }
  out
}


#' @keywords internal
fit_codilution_series <- function(measured,
                                  series_1,
                                  series_2,
                                  e_0,
                                  GR_0,
                                  normalization_type,
                                  fit_args = list(),
                                  force_fit = TRUE) {
  ratio <- unique(
    gDRutils::round_concentration(
      measured[[series_2]] / measured[[series_1]],
      ndigit = 1
    )
  )
  if (length(ratio) != 1L) {
    stop("more than one ratio between 'series_2' and 'series_1' detected")
  }

  measured$summed_conc <- measured[[series_1]] + measured[[series_2]]
  keep <- setdiff(colnames(measured), c(series_1, series_2))
  codilution_fit <- .fit_combo_series(
    measured[, keep, with = FALSE],
    conc_col = "summed_conc",
    e_0 = e_0,
    GR_0 = GR_0,
    normalization_type = normalization_type,
    cap = 0.2,
    force_fit = force_fit,
    fit_args = fit_args
  )

  codilution_fit$ratio <- ratio
  codilution_fit
}


#' Layout of one drug pair and cell line
#'
#' @param conc_1 numeric vector with the concentrations of drug 1 in the wells with both drugs
#' @param conc_2 numeric vector with the concentrations of drug 2 in the same wells
#'
#' @return string with the layout of \code{gDRutils::get_combo_layout()}: \code{"matrix"},
#'   \code{"cotreatment"} or \code{"codilution"}; \code{NA} without wells with both drugs
#' @keywords internal
.pair_layout <- function(conc_1, conc_2) {
  ids <- gDRutils::get_env_identifiers(c("drug_name", "drug_name2", "cellline_name", "concentration", "concentration2"),
                                       simplify = FALSE)
  dt <- data.table::data.table("drug_1", "drug_2", "cell_line", conc_1, conc_2)
  data.table::setnames(dt, unlist(ids))
  layout <- gDRutils::get_combo_layout(dt)$combo_layout
  if (length(layout)) {
    layout
  } else {
    NA_character_
  }
}
