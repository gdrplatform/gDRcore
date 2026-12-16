#' Rename the identifier columns of an input table to the gDR defaults
#'
#' Takes a long table whose identifier columns carry the user's own names and
#' renames them to the default gDR names (see
#' \code{\link[gDRutils]{get_default_identifiers}}), so that the pipeline and
#' every object it creates use one set of column names. The mapping is kept as
#' the \code{"gDR_input_identifiers"} attribute of the table, from which
#' \code{create_SE()} stores it in \code{metadata(se)$input_identifiers}, so
#' that the results can later be exported or labelled under the user's names;
#' nothing reads it yet.
#'
#' \code{barcode} and \code{template}, which accept several column names, are
#' renamed to the first of them (\code{"Barcode"}, \code{"Template"}). The well
#' position columns and the untreated tags (values, not columns) are not mapped:
#' name the columns \code{WellRow} and \code{WellColumn}, and set custom
#' untreated tags with \code{\link[gDRutils]{set_env_identifier}}.
#'
#' Custom column names set in the session with
#' \code{\link[gDRutils]{set_env_identifier}} still work but are the legacy
#' route. An identifier cannot be given both ways: the function stops if the
#' session holds a custom name for an identifier it maps.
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
  checkmate::assert_subset(unname(input_identifiers), .mappable_identifiers())

  defaults <- gDRutils::get_default_identifiers()
  session <- gDRutils::get_env_identifiers()
  custom <- unname(input_identifiers)[!mapply(identical, session[input_identifiers], defaults[input_identifiers])]
  if (length(custom) > 0) {
    stop(sprintf(paste("the session holds custom names for %s; reset them with",
                       "gDRutils::reset_env_identifiers() or leave them out of 'input_identifiers'"),
                 toString(sprintf("'%s'", custom))))
  }

  missing_cols <- setdiff(names(input_identifiers), names(x))
  if (length(missing_cols) > 0) {
    stop(sprintf("column(s) mapped in 'input_identifiers' not found in the data: %s",
                 toString(sprintf("'%s'", missing_cols))))
  }

  renamed <- .input_identifier_columns(input_identifiers)
  taken <- intersect(setdiff(renamed, names(renamed)), names(x))
  if (length(taken) > 0) {
    stop(sprintf("the data already has column(s) %s, so the mapped column(s) cannot be renamed to them",
                 toString(sprintf("'%s'", taken))))
  }

  x <- data.table::copy(x)
  data.table::setnames(x, names(renamed), unname(renamed))
  data.table::setattr(x, "gDR_input_identifiers", as.list(input_identifiers))
  x
}

# The identifiers a column can be mapped to: all but the untreated tags, which are values, and
# the well position, which is two columns.
#' @keywords internal
.mappable_identifiers <- function() {
  setdiff(names(gDRutils::get_default_identifiers()), c("untreated_tag", "well_position"))
}

# The new name of each mapped column (named by the user's column): the default name of its
# identifier, the first one for identifiers that accept several.
#' @keywords internal
.input_identifier_columns <- function(input_identifiers) {
  defaults <- gDRutils::get_default_identifiers()
  out <- vapply(unname(input_identifiers), function(k) defaults[[k]][[1]], character(1))
  names(out) <- names(input_identifiers)
  out
}

# Column names given under the user's names, translated to the gDR names.
#' @keywords internal
.translate_input_columns <- function(cols, input_identifiers) {
  renamed <- .input_identifier_columns(input_identifiers)
  hit <- cols %in% names(renamed)
  cols[hit] <- renamed[cols[hit]]
  cols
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
