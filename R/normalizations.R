# The normalizations a step works on come from the record of the experiment type in the registry
# (gDRutils::get_experiment_normalizations()), not from a list written into the code.


# The normalizations that the steps of a combination can compute. They are not a default but what
# the code knows how to do: the series fits take x_0 from the meaning of the normalization (e_0
# for RV, GR_0 for GR) and the Bliss expectation has a formula for each of the two, so another
# normalization has no formula there.
.COMBO_NORMALIZATIONS <- c("RV", "GR")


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
