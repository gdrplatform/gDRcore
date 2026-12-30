# The normalizations a step works on come from the record of the experiment type in the registry
# (gDRutils::get_experiment_normalizations()), not from a list written into the code.


# The normalizations that the steps of a combination can compute, with what each step needs to know
# about them. They are not a default but what the code knows how to do: the series fits take x_0 from
# the meaning of the normalization (e_0 for RV, GR_0 for GR), the Bliss expectation has a formula for
# each of the two, and the isobolograms start at a response level that depends on the scale. Another
# normalization has no formula here, so every step stops on it with its name. This is the one source
# of the HSA and Bliss formulas: calculate_HSA(), calculate_Bliss(), bliss_fit_fn() and hss_fit_fn()
# all call .expected_hsa() and .expected_bliss().
.COMBO_FORMULAS <- list(
  RV = list(
    bliss = function(x, y) x * y,
    iso_floor = 0.2
  ),
  # Holbeck et al., Cancer Res 2017, 77(13): growth rates multiply, not GR values
  GR = list(
    bliss = function(x, y) 2 ^ (log2(x + 1) * log2(y + 1)) - 1,
    iso_floor = -0.25
  )
)
.COMBO_NORMALIZATIONS <- names(.COMBO_FORMULAS)
# the names of the metric columns that older callers pass for the two normalizations
.COMBO_NORMALIZATION_ALIASES <- c(RelativeViability = "RV", GRvalue = "GR")


#' The combination formulas of one normalization
#'
#' @param normalization_type string; a normalization id, or the name of its metric column
#'   (\code{RelativeViability}, \code{GRvalue})
#' @param caller string; the function, for the message
#'
#' @return the entry of \code{.COMBO_FORMULAS}; stops, naming the normalization, when there is none
#'
#' @keywords internal
.combo_formulas <- function(normalization_type, caller) {
  checkmate::assert_string(normalization_type, .var.name = "normalization_type")
  id <- if (normalization_type %in% names(.COMBO_NORMALIZATION_ALIASES)) {
    .COMBO_NORMALIZATION_ALIASES[[normalization_type]]
  } else {
    normalization_type
  }
  if (!id %in% .COMBO_NORMALIZATIONS) {
    stop(sprintf("%s has no formula for the normalization '%s'; it computes only %s.",
                 caller, normalization_type, toString(.COMBO_NORMALIZATIONS)), call. = FALSE)
  }
  .COMBO_FORMULAS[[id]]
}


#' The expected response of a combination under HSA and under Bliss
#'
#' HSA expects the stronger single agent, which is the lower response for both normalizations.
#' Bliss expects the product of the single-agent responses (for GR, of the growth rates), and the
#' stronger agent when either response is negative, where a product would read as synergy.
#'
#' @param x,y numeric vectors; the responses of the two single agents at the same points
#' @param normalization_type string; see \code{.combo_formulas}
#' @param caller string; the function, for the message
#'
#' @return numeric vector of the expected responses
#'
#' @keywords internal
.expected_hsa <- function(x, y, normalization_type, caller = "calculate_HSA()") {
  .combo_formulas(normalization_type, caller)
  pmin(x, y)
}

#' @rdname dot-expected_hsa
#' @keywords internal
.expected_bliss <- function(x, y, normalization_type, caller = "calculate_Bliss()") {
  bliss <- .combo_formulas(normalization_type, caller)$bliss
  ifelse(x < 0 | y < 0, pmin(x, y), bliss(x, y))
}


#' Resolve the normalizations a step works on
#'
#' \code{NULL} stands for the normalizations that the record of \code{data_type} declares. A value
#' that the record does not declare stops with its name, so a typo or a normalization of another
#' type is not dropped without a word.
#'
#' @param normalization_types character vector, or \code{NULL} for the declared ones
#' @param data_type string; the name or key of the experiment type
#' @param arg string; the name of the argument, for the message
#'
#' @return character vector of normalization ids
#'
#' @keywords internal
.resolve_normalizations <- function(normalization_types, data_type, arg = "normalization_types") {
  declared <- gDRutils::get_experiment_normalizations(data_type)
  if (is.null(normalization_types)) {
    return(declared)
  }
  checkmate::assert_character(normalization_types, min.len = 1L, any.missing = FALSE,
                              .var.name = arg)
  undeclared <- setdiff(normalization_types, declared)
  if (length(undeclared) > 0L) {
    stop(sprintf(
      paste("%s %s: the experiment type '%s' declares only %s.",
            "Declare the normalization in the record of the type",
            "(gDRutils::register_experiment_type())."),
      arg, toString(sQuote(undeclared, q = FALSE)), data_type, toString(declared)
    ), call. = FALSE)
  }
  normalization_types
}


#' Keep the normalizations that the combination steps can compute
#'
#' Warns, naming them, about the normalizations that a combination step has no formula for
#' (see \code{.COMBO_NORMALIZATIONS}); they are not computed. When none of the requested ones is
#' left, it stops with a message that names them and the experiment type, instead of passing an
#' empty selection to the step.
#'
#' @param normalization_types character vector of normalization ids
#' @param step string; the step, for the message
#' @param experiment_type string with the experiment type the normalizations come from, for the
#'   message, or \code{NULL}
#'
#' @return \code{normalization_types} without the ones the step cannot compute
#'
#' @keywords internal
.combo_normalizations <- function(normalization_types, step, experiment_type = NULL) {
  unsupported <- setdiff(normalization_types, .COMBO_NORMALIZATIONS)
  if (length(unsupported) > 0L && length(unsupported) == length(unique(normalization_types))) {
    stop(sprintf(
      "%s computes only the normalizations %s; %s%s, so there is nothing to compute.",
      step, toString(.COMBO_NORMALIZATIONS),
      if (is.null(experiment_type)) "" else sprintf("the experiment type '%s' gives ", experiment_type),
      toString(sQuote(unsupported, q = FALSE))
    ), call. = FALSE)
  }
  if (length(unsupported) > 0L) {
    warning(sprintf(
      "%s computes only the normalizations %s; %s not computed.",
      step, toString(.COMBO_NORMALIZATIONS), toString(sQuote(unsupported, q = FALSE))
    ), call. = FALSE)
  }
  intersect(normalization_types, .COMBO_NORMALIZATIONS)
}
