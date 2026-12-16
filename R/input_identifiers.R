#' Rename the identifier columns of an input table to the gDR defaults
#'
#' Takes a long table whose identifier columns carry the user's own names and
#' renames them to the default gDR names (see
#' \code{\link[gDRutils]{get_default_identifiers}}), so that the pipeline and
#' every object it creates use one set of column names. The mapping is kept as
#' the \code{"gDR_input_identifiers"} attribute of the table, from which
#' \code{create_SE()} stores it in \code{metadata(se)$input_identifiers}. The
#' results can then be exported back under the user's names.
#'
#' This replaces setting custom names in the session with
#' \code{\link[gDRutils]{set_env_identifier}}, which still works but is the
#' legacy route. The two cannot be combined: the function stops if the session
#' holds custom identifiers.
#'
#' @param x data.table with drug response data.
#' @param input_identifiers named character vector; the names are the columns
#' of \code{x}, the values the gDR identifiers they hold, e.g.
#' \code{c(Compound = "drug_name", Hours = "duration")}.
#'
#' @return \code{x} with the mapped columns renamed to the default gDR names and
#' the mapping in the \code{"gDR_input_identifiers"} attribute.
#'
#' @examples
#' dt <- data.table::data.table(Compound = "drug_001", Hours = 72)
#' dt <- apply_input_identifiers(dt, c(Compound = "drug", Hours = "duration"))
#' names(dt)
#' attr(dt, "gDR_input_identifiers")
#'
#' @keywords prepare_input
#' @export
apply_input_identifiers <- function(x, input_identifiers) {
  checkmate::assert_data_table(x)
  checkmate::assert_character(input_identifiers, min.len = 1, any.missing = FALSE, names = "unique")
  checkmate::assert_character(unname(input_identifiers), unique = TRUE)

  defaults <- gDRutils::get_default_identifiers()
  single <- names(defaults)[vapply(defaults, function(v) length(v) == 1L, logical(1))]
  checkmate::assert_subset(unname(input_identifiers), single)

  if (!identical(gDRutils::get_env_identifiers(), defaults)) {
    stop("the session holds custom identifiers; reset them with ",
         "gDRutils::reset_env_identifiers() and pass the column names in 'input_identifiers' only")
  }

  missing_cols <- setdiff(names(input_identifiers), names(x))
  if (length(missing_cols) > 0) {
    stop(sprintf("column(s) mapped in 'input_identifiers' not found in the data: %s",
                 toString(sprintf("'%s'", missing_cols))))
  }

  new_names <- unlist(defaults[input_identifiers], use.names = FALSE)
  taken <- intersect(setdiff(new_names, names(input_identifiers)), names(x))
  if (length(taken) > 0) {
    stop(sprintf("the data already has column(s) %s, so the mapped column(s) cannot be renamed to them",
                 toString(sprintf("'%s'", taken))))
  }

  x <- data.table::copy(x)
  data.table::setnames(x, names(input_identifiers), new_names)
  data.table::setattr(x, "gDR_input_identifiers", as.list(input_identifiers))
  x
}

# The mappings of the experiments of an MAE as one, or NULL. A column mapped to two different
# identifiers cannot be resolved, so it stops.
#' @keywords internal
.merge_input_identifiers <- function(mappings) {
  mappings <- Filter(Negate(is.null), mappings)
  if (length(mappings) == 0) {
    return(NULL)
  }
  merged <- unlist(mappings)
  merged <- merged[!duplicated(paste(names(merged), merged))]
  clash <- unique(names(merged)[duplicated(names(merged))])
  if (length(clash) > 0) {
    stop(sprintf("the experiments map column(s) %s to different gDR identifiers",
                 toString(sprintf("'%s'", clash))))
  }
  as.list(merged)
}
