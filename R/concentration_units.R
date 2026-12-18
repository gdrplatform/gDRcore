####
# Concentration units of an import
####
#
# The unit of each drug is resolved when the data is imported (gDRimport::resolve_concentration_units())
# and travels with the table in the import record, the "gDR_import" attribute. create_SE() stores it
# with gDRutils::set_drug_units(), keyed by the drug, so nothing that swaps the drug slots has to
# know it. The unit never is a column of the table: a unit column that is empty on the controls
# would enter the keys that match the controls.

# the columns of the units table of the import record; converted_from is optional
.UNITS_COLUMNS <- c("drug", "unit", "source", "level")

# the sources that the stored record of gDRutils::set_drug_units() knows
.UNIT_SOURCES <- c("declared", "read", "converted", "assumed")


#' Carry the concentration units of an import in its record
#'
#' The unit of each drug is resolved at import (see
#' \code{gDRimport::resolve_concentration_units()}) and travels with the table in the
#' import record, the \code{gDR_import} attribute that \code{merge_data()} and the annotation
#' functions keep. \code{set_import_units()} puts the units into that record, in the element
#' \code{units}, and \code{warn_assumed_units()} warns once for the drugs whose unit was assumed.
#' \code{create_SE()} stores the units in each experiment with
#' \code{gDRutils::set_drug_units()}, and the import step of the provenance of the experiment
#' (\code{provenance$steps$import}) keeps the table, with the level at which each unit was given.
#' A drug without an entry is stored as uM with the source \code{assumed}. A table without
#' \code{units} stores no record: the object is read like one stored before units were recorded,
#' and \code{gDRutils::get_drug_units()} warns that the unit is assumed.
#'
#' \code{warn_assumed_units()} gives one warning of the class \code{gDR_units_assumed}, which
#' names the drugs (at most ten, then the number of the others), says what was assumed and how to
#' silence the warning: give the unit per well, per drug, per plate or by argument. A table
#' whose units are all declared or read gives no warning. The warning is given once for an
#' import: the record is marked, and neither a second call nor
#' \code{\link{runDrugResponseProcessingPipeline}} warns again for a marked record. A table
#' without \code{units} in its record is not warned about (the data does not say how it was
#' imported), and neither is a table that has been marked.
#'
#' @param x a \code{data.table} with a \code{gDR_import} record (a table that
#'   \code{merge_data()} or \code{gDR::import_data()} returned), or any \code{data.table}
#'   (the record is then created).
#' @param units \code{NULL} (the table keeps no units) or a table with one row per drug and the
#'   columns \code{drug} (the value of the drug identifier), \code{unit}, \code{source}
#'   (\code{declared}, \code{read}, \code{converted} or \code{assumed}) and \code{level} (where the
#'   unit was given, for example \code{well}, \code{drug_table}, \code{plate}, \code{run} or
#'   \code{assumed}), and optionally \code{converted_from}; as returned in the element
#'   \code{units} of \code{gDRimport::load_data()}.
#'
#' @return \code{set_import_units()}: \code{x}, with the record updated. The table is changed by
#'   reference, as \code{data.table::setattr()} does. \code{warn_assumed_units()}: \code{x}, with
#'   the record marked as warned, invisibly.
#'
#' @examples
#' dt <- data.table::data.table(Gnumber = "G1", Concentration = 1)
#' units <- data.frame(drug = "G1", unit = "nM", source = "declared", level = "run")
#' dt <- set_import_units(dt, units)
#' attr(dt, "gDR_import")$units
#' dt <- warn_assumed_units(dt)
#'
#' @keywords utils
#' @rdname import_units
#' @export
set_import_units <- function(x, units) {
  checkmate::assert_data_table(x)
  record <- attr(x, "gDR_import", exact = TRUE)
  if (is.null(record)) {
    record <- list()
  }
  record[["units"]] <- if (is.null(units)) NULL else .check_import_units(units)
  record[["units_warned"]] <- NULL
  data.table::setattr(x, "gDR_import", record)
  invisible(x)
}


#' @rdname import_units
#' @export
warn_assumed_units <- function(x) {
  checkmate::assert_data_table(x)
  record <- attr(x, "gDR_import", exact = TRUE)
  if (!isTRUE(record[["units_warned"]])) {
    .signal_units_assumed(record[["units"]])
    # marked even when nothing was assumed: the import has been looked at
    if (!is.null(record[["units"]])) {
      record[["units_warned"]] <- TRUE
      data.table::setattr(x, "gDR_import", record)
    }
  }
  invisible(x)
}


# Validate the table of units of an import record and return it as a plain data.frame (which is
# what the record keeps, as it keeps the table of input files).
#' @keywords internal
#' @noRd
.check_import_units <- function(units) {
  checkmate::assert_class(units, "data.frame", .var.name = "units")
  checkmate::assert_names(names(units), must.include = .UNITS_COLUMNS, .var.name = "names(units)")
  out <- data.frame(
    drug = as.character(units[["drug"]]),
    unit = gDRutils::normalize_unit(as.character(units[["unit"]])),
    source = as.character(units[["source"]]),
    level = as.character(units[["level"]]),
    stringsAsFactors = FALSE
  )
  if (!is.null(units[["converted_from"]])) {
    out[["converted_from"]] <- as.character(units[["converted_from"]])
  }
  if (anyNA(out$drug) || any(!nzchar(out$drug)) || anyDuplicated(out$drug)) {
    stop("'units' needs one row for each drug, with the value of its identifier", call. = FALSE)
  }
  bad <- setdiff(out$source, .UNIT_SOURCES)
  if (length(bad)) {
    stop(sprintf("'units' has an unknown source: %s; the sources are: %s",
                 toString(sprintf("'%s'", bad)), toString(.UNIT_SOURCES)), call. = FALSE)
  }
  # the rules of gDRutils::set_drug_units(), which stores the units in create_SE(): a converted unit
  # keeps the unit it had, and no other source has one
  converted_from <- if (is.null(out[["converted_from"]])) rep(NA_character_, NROW(out)) else out[["converted_from"]]
  lacking <- out$drug[out$source == "converted" & is.na(converted_from)]
  if (length(lacking)) {
    stop(sprintf("'units' has the source 'converted' without 'converted_from' for drug(s) %s: give the unit it had",
                 .quote_drugs(lacking)), call. = FALSE)
  }
  stray <- out$drug[out$source != "converted" & !is.na(converted_from)]
  if (length(stray)) {
    stop(sprintf("'units' has 'converted_from' for drug(s) %s, whose source is not 'converted'",
                 .quote_drugs(stray)), call. = FALSE)
  }
  out
}


# The drugs as a text for a message, quoted: at most ten, then the number of the others.
#' @keywords internal
#' @noRd
.quote_drugs <- function(drugs) {
  shown <- toString(sprintf("'%s'", utils::head(drugs, 10L)))
  if (length(drugs) > 10L) {
    shown <- sprintf("%s and %d more", shown, length(drugs) - 10L)
  }
  shown
}


# Give the warning, if the units say that something was assumed. The drugs are named: at most ten.
#' @keywords internal
#' @noRd
.signal_units_assumed <- function(units) {
  if (is.null(units)) {
    return(invisible(character(0)))
  }
  drugs <- as.character(units[["drug"]][units[["source"]] %in% "assumed"])
  if (!length(drugs)) {
    return(invisible(character(0)))
  }
  shown <- .quote_drugs(drugs)
  msg <- sprintf(
    paste0("No concentration unit was given for %s: the concentrations are taken as uM and recorded as ",
           "assumed, not declared. If they are in another unit, give the unit per well, per drug, per plate or ",
           "by argument (concentration_unit, drug_units) and import again."),
    shown
  )
  warning(structure(
    class = c("gDR_units_assumed", "warning", "condition"),
    list(message = msg, call = NULL, drugs = drugs)
  ))
  invisible(drugs)
}


# The units of an import record as stored on an experiment: the entries of the drugs that the
# experiment has; a drug without an entry is assumed to be in uM. `drugs` are the values of the
# drug identifiers of the rows of the experiment. Without units nothing is stored: the data does
# not say how its concentrations were given, and an experiment without a record is read by
# gDRutils::get_drug_units() as uM, assumed, with a warning. A record of assumed units would
# take that warning away.
#' @keywords internal
#' @noRd
.store_drug_units <- function(se, units, drugs) {
  if (is.null(units) || !length(drugs)) {
    return(se)
  }
  n <- length(drugs)
  unit <- rep("uM", n)
  source <- rep("assumed", n)
  converted_from <- rep(NA_character_, n)
  idx <- match(drugs, as.character(units[["drug"]]))
  has <- !is.na(idx)
  unit[has] <- as.character(units[["unit"]])[idx[has]]
  source[has] <- as.character(units[["source"]])[idx[has]]
  if (!is.null(units[["converted_from"]])) {
    converted_from[has] <- as.character(units[["converted_from"]])[idx[has]]
  }
  gDRutils::set_drug_units(
    se,
    data.table::data.table(
      drug = drugs, unit = unit, unit_source = source, converted_from = converted_from
    )
  )
}


# The drug identifiers that the rows of an experiment hold: the values of the drug, drug2 and
# drug3 columns, without the untreated tags. Does not use the getter of gDRutils, which would
# warn about an experiment that has no record yet.
#' @keywords internal
#' @noRd
.drugs_of_rows <- function(df) {
  cols <- unlist(gDRutils::get_env_identifiers(c("drug", "drug2", "drug3"), simplify = FALSE),
                 use.names = FALSE)
  cols <- intersect(cols, names(df))
  untreated <- gDRutils::get_env_identifiers("untreated_tag")
  ids <- unique(unlist(lapply(cols, function(j) as.character(df[[j]])), use.names = FALSE))
  ids[!is.na(ids) & nzchar(ids) & !ids %in% untreated]
}


# The record of an experiment as a table of an import record (drug, unit, source, level,
# converted_from), or NULL when the experiment has none. The record is read with
# gDRutils::get_drug_units(), which validates it and decides which schema it reads. Only the drugs
# that the experiment has and the record lists are asked for: a drug the record does not list is
# not made up here (it stays out and reads as assumed where it is stored again), and the getter,
# which warns once per session about a drug it has to assume, has nothing to warn about.
#' @keywords internal
#' @noRd
.units_of_se <- function(se) {
  record <- S4Vectors::metadata(se)[["drug_units"]]
  if (is.null(record) || !length(record[["units"]])) {
    return(NULL)
  }
  drugs <- intersect(.drugs_of_se(se), names(record[["units"]]))
  if (!length(drugs)) {
    return(NULL)
  }
  got <- gDRutils::get_drug_units(se, drugs = drugs)
  data.frame(
    drug = got$drug,
    unit = got$unit,
    source = got$unit_source,
    level = "stored",
    converted_from = got$converted_from,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}


# The drug identifiers that the rows of an experiment hold, in the columns that its own identifiers
# name for the drug slots (as .drugs_of_rows(), with the identifiers of the object in place of the
# identifiers of the session): without the untreated tags and without missing values.
#' @keywords internal
#' @noRd
.drugs_of_se <- function(se) {
  rd <- SummarizedExperiment::rowData(se)
  slot_column <- function(role) {
    column <- intersect(gDRutils::get_SE_identifiers(se, role, simplify = TRUE), colnames(rd))
    if (length(column)) column[[1L]] else character(0)
  }
  cols <- unlist(lapply(c("drug", "drug2", "drug3"), slot_column), use.names = FALSE)
  untreated <- gDRutils::get_SE_identifiers(se, "untreated_tag", simplify = TRUE)
  ids <- unique(unlist(lapply(cols, function(j) as.character(rd[[j]])), use.names = FALSE))
  ids[!is.na(ids) & nzchar(ids) & !ids %in% untreated]
}


# Put the units of an experiment into the import record of the raw data it gave; the table as it
# is when the experiment has none.
#' @keywords internal
#' @noRd
.with_units_record <- function(dt, units) {
  if (is.null(units)) {
    return(dt)
  }
  set_import_units(dt, units)
}


# The units that several experiments record, one row for each drug. A drug with two units is an
# error: the raw data of the objects has one unit for a drug. The source of a drug that is assumed
# in one experiment is assumed.
#' @keywords internal
#' @noRd
.merge_stored_units <- function(units_list) {
  units_list <- Filter(Negate(is.null), units_list)
  if (!length(units_list)) {
    return(NULL)
  }
  all_units <- do.call(rbind, lapply(units_list, function(u) {
    if (is.null(u[["converted_from"]])) u[["converted_from"]] <- NA_character_
    u[c("drug", "unit", "source", "level", "converted_from")]
  }))
  out <- all_units[!duplicated(all_units$drug), , drop = FALSE]
  for (i in seq_len(NROW(out))) {
    mine <- all_units[all_units$drug == out$drug[[i]], , drop = FALSE]
    if (length(unique(mine$unit)) > 1L) {
      stop(sprintf(
        paste0("The drug '%s' has more than one concentration unit in the experiments: %s. The raw data of ",
               "an object has one unit for a drug: import the experiments again with the same unit."),
        out$drug[[i]], toString(sprintf("'%s'", unique(mine$unit)))
      ), call. = FALSE)
    }
    if (any(mine$source == "assumed")) {
      out$source[[i]] <- "assumed"
      out$converted_from[[i]] <- NA_character_
    }
  }
  rownames(out) <- NULL
  out
}
