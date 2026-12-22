#' @noRd
#' @keywords internal
#'
.create_mapping_factors <- function(rowdata, coldata) {

  col_id <- rownames(coldata)
  row_id <- rownames(rowdata)

  mapping_grid <- data.table::CJ(
    col_id = col_id,
    row_id = row_id
  )

  rowdata_dt <- data.table::as.data.table(rowdata)
  coldata_dt <- data.table::as.data.table(coldata)

  rowdata_dt[, row_id := row_id]
  coldata_dt[, col_id := col_id]

  dt <- coldata_dt[rowdata_dt[mapping_grid, on = "row_id"], on = "col_id"]
  dt[, rn := as.character(.I)]
}


#' cleanup_metadata
#'
#' Cleanup a data.table with metadata
#'
#' @param df_metadata a data.table with metadata
#' @param cell_line_annotation optional data.table with cell line annotations;
#'   if NULL (default), they are read with \code{get_cell_line_annotation()}
#' @param drug_annotation optional data.table with drug annotations;
#'   if NULL (default), they are read with \code{get_drug_annotation()}
#'
#' @examples
#'
#' df <- data.table::data.table(
#'   clid = "CELL_LINE",
#'   Gnumber = "DRUG_1",
#'   Concentration = c(0, 1),
#'   Duration = 72
#' )
#' cleanup_df <- cleanup_metadata(df)
#'
#' @return a data.table with cleaned metadata
#' @details Adds annotations and check whether user provided correct input data. For each cell line
#'   and drug, an annotation value that the input data give (a name, a tissue, a mechanism of
#'   action) is kept; the annotation table, or the annotation package, fills the values the input
#'   lacks, and the identifier and \code{"unknown"} fill the rest.
#' @keywords utils
#' @export
#'
cleanup_metadata <- function(df_metadata,
                             cell_line_annotation = NULL,
                             drug_annotation = NULL) {

  # Assertions:
  checkmate::assert_data_table(df_metadata)
  checkmate::assert_data_table(cell_line_annotation, null.ok = TRUE)
  checkmate::assert_data_table(drug_annotation, null.ok = TRUE)

  # Round duration to 6 digits.
  duration_id <- gDRutils::get_env_identifiers("duration")
  df_metadata[[duration_id]] <- round(as.numeric(df_metadata[[duration_id]]), 6)

  cl_ann <- if (!is.null(cell_line_annotation)) {
    cell_line_annotation
  } else {
    get_cell_line_annotation(df_metadata)
  }
  cl_ann <- prefer_input_annotation(cl_ann, input_annotation(df_metadata, "cell_line"), "cell_line")
  df_metadata <- annotate_dt_with_cell_line(df_metadata,
                                            cell_line_annotation = cl_ann)

  drug_conc_cols <- unlist(
    gDRutils::get_env_identifiers(
      c(
        "drug",
        "drug2",
        "drug3",
        "concentration",
        "concentration2",
        "concentration3"
      ),
      simplify = FALSE
    )
  )
  drug_conc_cols <- drug_conc_cols[drug_conc_cols %in% names(df_metadata)]
  split_idx <- stringr::str_extract(names(drug_conc_cols), "[0-9]")
  split_idx[is.na(split_idx)] <- 1
  drug_conc_cols_list <- split(drug_conc_cols, split_idx)
  drug_conc_cols_list <- lapply(drug_conc_cols_list, function(x) {
    names(x) <- gsub("[0-9]", "", names(x))
    x
  })

  idfs_len <- vapply(drug_conc_cols_list, length, FUN.VALUE = numeric(1))

  if (any(idfs_len != 2)) {
    df_metadata[, (intersect(unlist(gDRutils::get_env_identifiers(
      paste0(c("drug", "drug_name", "drug_moa", "concentration"),
             names(drug_conc_cols_list[which(idfs_len != 2)])),
      simplify = FALSE)), names(df_metadata))) := NULL]
    drug_conc_cols_list <- drug_conc_cols_list[-which(idfs_len != 2)]
  }

  # clean up concentration fields
  for (i in drug_conc_cols_list) {
    conc_id <- i[["concentration"]]
    drug_id <- i[["drug"]]
    untrt_id <- gDRutils::get_env_identifiers("untreated_tag")

    df_metadata[[conc_id]] <- ifelse(
      is.na(df_metadata[[conc_id]]),
      0,
      df_metadata[[conc_id]]
    )

    # set all untreated to 0
    df_metadata[df_metadata[[drug_id]] %in% untrt_id, conc_id] <- 0

    df_metadata[[conc_id]] <-
      10 ^ round(log10(as.numeric(df_metadata[[conc_id]])), 6)
    df_metadata[[drug_id]] <- ifelse(
      is.na(df_metadata[[drug_id]]) & df_metadata[[conc_id]] == 0,
      untrt_id[[1]],
      df_metadata[[drug_id]]
    )
  }

  dr_ann <- if (!is.null(drug_annotation)) {
    drug_annotation
  } else {
    get_drug_annotation(df_metadata)
  }
  dr_ann <- prefer_input_annotation(dr_ann, input_annotation(df_metadata, "drug"), "drug")
  df_metadata <- annotate_dt_with_drug(df_metadata,
                                       drug_annotation = dr_ann)
  df_metadata
}


#' Order_result_df
#'
#' Order a data.table with results
#'
#' @param df_ a data.table with results
#'
#' @keywords utils
#' @return a ordered data.table with results
#'
#' @keywords internal
order_result_df <- function(df_) {

  # Assertions:

  checkmate::assert_data_table(df_)

  ordered_1 <- gDRutils::get_header("ordered_1")
  ordered_2 <- gDRutils::get_header("ordered_2")
  cols <- c(
    ordered_1,
    setdiff(colnames(df_), c(ordered_1, ordered_2)),
    ordered_2
  )

  cols <- intersect(cols, colnames(df_))

  row_order_col <-
    unlist(intersect(
      c(
        gDRutils::get_env_identifiers(
          c("cellline_name", "duration", "drug_name"),
          simplify = FALSE
        ),
        "Concentration",
        paste0(
          c(
            paste0(gDRutils::get_env_identifiers("drug_name"), "_"),
            "Concentration_"
          ),
          sort(rep(2:10, 2))
        ),
        setdiff(colnames(df_), c(ordered_1, ordered_2))
      ),
      cols
    ))

  cols <- unlist(cols)
  data.table::setorderv(df_, row_order_col)
  df_ <- df_[, cols, with = FALSE]

  return(df_)
}

#' Detect model of data
#'
#' @param x data.table with raw data or SummarizedExperiment object
#'          with gDR assays
#'
#' @examples
#' data_model("single-agent")
#'
#' @return string with the information of the raw data follows single-agent or
#' combination data model
#' @keywords utils
#' @export
data_model <- function(x) {
  UseMethod("data_model")
}


#' Detect model of data in data.table
#'
#' @param x data.table of raw drug response data
#'          containing both treated and untreated values.
#'
#' @return string with the information of the raw data follows single-agent or
#' combination data model
#' @keywords utils
#' @export
data_model.data.table <- function(x) {

  checkmate::assert_data_table(x)

  conc2 <- gDRutils::get_env_identifiers("concentration2")
  untreated_tag <- gDRutils::get_env_identifiers("untreated_tag")

  # the same rule as identify_data_type(): a plate imaged more than once, with a
  # reading at time zero
  if (length(.time_course_plates(x)$time_course) > 0) {
    gDRutils::get_supported_experiments("time-course")
  } else if (all(.get_default_combination_nested_identifiers() %in% colnames(x)) &&
             !all(x[[conc2]] %in% c(untreated_tag, 0))) {
    # It is combination if Concentration_2 exists and is not all 0 or vehicle
    gDRutils::get_supported_experiments("combo")
  } else if (.get_default_single_agent_nested_identifiers() %in% colnames(x)) {
    gDRutils::get_supported_experiments("sa")
  } else {
    stop("Unknown data model")
  }
}

#' Detect model of data from experiment name
#'
#' The data model is the group of the record of the experiment type in the
#' experiment-type registry, see \code{gDRutils::get_experiment_type()}: the
#' co-dilution experiment, for example, follows the single-agent data model.
#'
#' @param x string with experiment name
#'
#' @return string with the data model (the experiment group) of the experiment:
#' single-agent, combination or time-course for the built-in experiments
#' @keywords utils
#' @export
data_model.character <- function(x) {

  checkmate::assert_string(x)
  checkmate::assert_subset(x, gDRutils::get_supported_experiments())

  # the group of the record of the experiment type (single-agent for co-dilution)
  gDRutils::get_experiment_type(x)[["group"]]
}


#' Validate availability of data models
#'
#' @param d_types character vector with experiment names in \code{MultiAssayExperiment} object
#' @param s_d_models character vector with names of supported experiment
#'
#' @keywords internal
validate_data_models_availability <- function(d_types, s_d_models) {
  checkmate::assert_character(d_types)
  checkmate::assert_character(s_d_models, null.ok = TRUE)

  # the groups of the registry records, in the order of get_experiment_groups()
  recs <- gDRutils::get_experiment_types()
  groups <- vapply(recs, function(r) r[["group"]], character(1))
  req_d_models <- unique(groups)
  req_d_models <- req_d_models[req_d_models %in% groups[names(recs) %in% d_types]]
  f_models <- req_d_models[!req_d_models %in% s_d_models]
  if (length(f_models)) {
    msg1 <-
      sprintf(
        "'nested_identifiers_l' lacks information for the following data model(s): '%s'",
        toString(f_models)
      )
    stop(msg1)
  }
}

#' Get default nested identifiers
#'
#' @param x data.table with raw data or \code{SummarizedExperiment} object
#' with gDR assays
#' @param data_model data model (experiment group), for example single-agent
#' vs combination
#'
#' @details The nested identifiers of a data model are the nested roles of its
#' record in the experiment-type registry (\code{gDRutils::get_experiment_type()}),
#' resolved to column names: those of the session for a \code{data.table}, those
#' stored in the object for a \code{SummarizedExperiment}.
#'
#' @examples
#' get_default_nested_identifiers(data.table::data.table())
#'
#' @return vector of nested identifiers
#'
#' @keywords utils
#' @export
get_default_nested_identifiers <- function(x, data_model = NULL) {
  UseMethod("get_default_nested_identifiers")
}


#' @export
#' @keywords utils
#' @rdname get_default_nested_identifiers
get_default_nested_identifiers.data.table <- function(x, data_model = NULL) {

  checkmate::assert_data_table(x)
  checkmate::assert_choice(data_model, .data_model_choices(), null.ok = TRUE)

  .get_default_nested_identifiers(se = NULL, data_model = NULL)

}

#' @export
#' @keywords utils
#' @rdname get_default_nested_identifiers
get_default_nested_identifiers.SummarizedExperiment <- function(
    x,
    data_model = NULL) {

  .get_default_nested_identifiers(x, data_model)
}

# The nested identifiers of every experiment group, or of one group: the nested roles of the
# registry record of the group, resolved to column names by resolve_roles().
#' @keywords utils
#' @keywords internal
.get_default_nested_identifiers <- function(se = NULL, data_model = NULL) {

  checkmate::assert_choice(data_model, .data_model_choices(), null.ok = TRUE)

  groups <- names(gDRutils::get_experiment_groups())
  # a name that is not a group (co-dilution) has no entry, as before
  if (!is.null(data_model)) {
    return(if (data_model %in% groups) .group_nested_identifiers(data_model, se))
  }

  stats::setNames(lapply(groups, .group_nested_identifiers, se = se), groups)
}

# What a data model can be called: an experiment name, or the name of a group (the two are
# the same for the built-in experiments, except for co-dilution, which has no group of its own).
#' @keywords utils
#' @keywords internal
.data_model_choices <- function() {
  union(gDRutils::get_supported_experiments(), names(gDRutils::get_experiment_groups()))
}

# The record that stands for an experiment group: among the live records of the group (a legacy
# record keeps old objects valid and has no pipeline behaviour), the one that bears the name of the
# group (single-agent for the group of single-agent and co-dilution), otherwise the first one in
# the order of the registry (built-in types, then registration order). A group without a live
# record is represented in the same way by its legacy records.
#' @keywords utils
#' @keywords internal
.group_record <- function(group) {
  .pick_group_record(gDRutils::get_experiment_types(), group)
}

# The rule of .group_record() on a list of records named by type, so that it can be checked on
# records of any status.
#' @keywords utils
#' @keywords internal
.pick_group_record <- function(recs, group) {
  in_group <- recs[vapply(recs, function(r) identical(r[["group"]], group), logical(1))]
  if (length(in_group) == 0L) {
    stop(sprintf("No experiment type belongs to the group '%s'", group))
  }
  live <- in_group[vapply(in_group, function(r) identical(r[["status"]], "live"), logical(1))]
  candidates <- if (length(live) > 0L) live else in_group
  if (group %in% names(candidates)) candidates[[group]] else candidates[[1L]]
}

#' @keywords utils
#' @keywords internal
.group_nested_identifiers <- function(group, se = NULL) {
  resolve_roles(.group_record(group)[["nested_roles"]], se = se)
}

# The nested identifiers of one experiment type, by name or key: the nested roles of its
# record, resolved to column names.
#' @keywords utils
#' @keywords internal
.type_nested_identifiers <- function(type, se = NULL) {
  resolve_roles(gDRutils::get_experiment_type(type)[["nested_roles"]], se = se)
}

#' @keywords utils
#' @keywords internal
.get_default_single_agent_nested_identifiers <- function(se = NULL) {
  .type_nested_identifiers(gDRutils::get_supported_experiments("sa"), se)
}

#' @keywords utils
#' @keywords internal
.get_default_combination_nested_identifiers <- function(se = NULL) {
  .type_nested_identifiers(gDRutils::get_supported_experiments("combo"), se)
}

#' @keywords utils
#' @keywords internal
.get_default_time_course_nested_identifiers <- function(se = NULL) {
  .type_nested_identifiers(gDRutils::get_supported_experiments("time-course"), se)
}

# Resolve identifier roles (the keys of the identifier list, for example "concentration") to
# column names. This is the one place where a role becomes a name, for the nested identifiers
# and for whatever reads the roles of a registry record next:
#   - identifiers: an explicit named list or vector, role -> column name(s), takes precedence;
#   - se: the identifiers stored in the SummarizedExperiment (gDRutils::get_SE_identifiers());
#   - neither: the identifiers of the session, for a table (gDRutils::get_env_identifiers()).
# Returns the column names as an unnamed character vector, in the order of the roles; a role
# that has several names contributes all of them.
#' @keywords utils
#' @keywords internal
resolve_roles <- function(roles, se = NULL, identifiers = NULL) {
  checkmate::assert_character(roles, any.missing = FALSE)
  checkmate::assert_class(se, "SummarizedExperiment", null.ok = TRUE)
  checkmate::assert_multi_class(identifiers, c("list", "character"), null.ok = TRUE)

  resolved <- if (!is.null(identifiers)) {
    missing_roles <- setdiff(roles, names(identifiers))
    if (length(missing_roles) > 0L) {
      stop(sprintf(
        "'identifiers' lacks the role(s): %s. It names: %s",
        toString(shQuote(missing_roles)), toString(shQuote(names(identifiers)))
      ))
    }
    identifiers[roles]
  } else if (is.null(se)) {
    gDRutils::get_env_identifiers(k = roles, simplify = FALSE)
  } else {
    gDRutils::get_SE_identifiers(se = se, id_type = roles, simplify = FALSE)
  }

  as.character(unlist(resolved, use.names = FALSE))
}

#' @keywords utils
#' @keywords internal
.catch_warnings <- function(x) {
  warn <- unlist(unique(x$warning))
  if (!is.null(warn)) {
    futile.logger::flog.warn(paste(warn, collapse = "\n"))
  }
}

#' @keywords internal
#' @noRd
rbindParallelList <- function(x, name) {
  dts <- lapply(x, function(elem) {
    data.table::as.data.table(elem[[name]])
  })
  S4Vectors::DataFrame(data.table::rbindlist(dts, fill = TRUE))
}

#' Value Matching
#'
#' Returns a lookup table or list of the positions of ALL matches of its first
#' argument in its second and vice versa. Similar to \code{\link{match}}, though
#' that function only returns the first match.
#'
#' This behavior can be imitated by using joins to create lookup tables, but
#' \code{matches} is simpler and faster: usually faster than the best joins in
#' other packages and thousands of times faster than the built in
#' \code{\link{merge}}.
#'
#' \code{all.x/all.y} correspond to the four types of database joins in the
#' following way:
#'
#' \describe{ \item{left}{\code{all.x=TRUE}, \code{all.y=FALSE}}
#' \item{right}{\code{all.x=FALSE}, \code{all.y=TRUE}}
#' \item{inner}{\code{all.x=FALSE}, \code{all.y=FALSE}}
#' \item{full}{\code{all.x=TRUE}, \code{all.y=TRUE}} }
#'
#' Note that \code{NA} values will match other \code{NA} values.
#'
#' @param x vector.  The values to be matched.  Long vectors are not currently
#'   supported.
#' @param y vector.  The values to be matched.  Long vectors are not currently
#'   supported.
#' @param all.x logical; if \code{TRUE}, then each value in \code{x} will be
#'   included even if it has no matching values in \code{y}
#' @param all.y logical; if \code{TRUE}, then each value in \code{y} will be
#'   included even if it has no matching values in \code{x}
#' @param list logical.  If \code{TRUE}, the result will be returned as a list
#'   of vectors, each vector being the matching values in y. If \code{FALSE},
#'   result is returned as a data.table with repeated values for each match.
#' @param indexes logical.  Whether to return the indices of the matches or the
#'   actual values.
#' @param nomatch the value to be returned in the case when no match is found.
#'   If not provided and \code{indexes=TRUE}, items with no match will be
#'   represented as \code{NA}.  If set to \code{NULL}, items with no match will
#'   be set to an index value of \code{length+1}.  If \code{indexes=FALSE}, they will
#'   default to \code{NA}.
#' @details Source of the function:
#' https://github.com/cran/grr/blob/master/R/grr.R
#'
#' @examples
#' mat_elem <- data.table::data.table(
#'   DrugName = rep(c("untreated", "drugA", "drugB", "untreated"), 2),
#'   DrugName_2 = rep(c("untreated", "vehicle", "drugA", "drugB"), 2),
#'   clid = rep(c("C1", "C2"), each = 4)
#' )
#' untreated_tag <- gDRutils::get_env_identifiers("untreated_tag")
#' ref_idx <- which(
#'   mat_elem$DrugName %in% untreated_tag |
#'    mat_elem$DrugName_2 %in% untreated_tag
#' )
#' ref <- mat_elem[ref_idx, ]
#' treated <- mat_elem[-ref_idx, ]
#' valid <- c("DrugName", "DrugName_2")
#' trt <- lapply(valid, function(x) {
#'   colnames <- c("clid", x)
#'   treated[, colnames, with = FALSE]
#' })
#' trt <- do.call(paste,
#'   do.call(rbind, lapply(trt, function(x) setNames(x, names(trt[[1]]))))
#' )
#' ref <- lapply(valid, function(x) {
#'   colnames <- c("clid", x)
#'   ref[, colnames, with = FALSE]
#' })
#' ref <- do.call(paste,
#'   do.call(rbind, lapply(ref, function(x) setNames(x, names(ref[[1]]))))
#' )
#' grr_matches(trt, ref, list = FALSE, all.y = FALSE)
#'
#' @return data.table
#'
#' @keywords utils
#' @export
grr_matches <- function(x,
                    y,
                    all.x = TRUE,
                    all.y = TRUE,
                    list = FALSE,
                    indexes = TRUE,
                    nomatch = NA) {
  result <- .Call("matches", x, y)
  result <- data.table::data.table(x = result[[1]], y = result[[2]])
  if (!all.y) {
    selected_rows <- which(result$x != length(x) + 1)
    result <- result[selected_rows, ]
  }
  if (!all.x) {
    selected_rows <- which(result$y != length(y) + 1)
    result <- result[selected_rows, ]
  }
  if (!indexes) {
    result$x <- x[result$x]
    result$y <- y[result$y]
  } else if (!is.null(nomatch)) {
    result$x[result$x == length(x) + 1] <- nomatch
    result$y[result$y == length(y) + 1] <- nomatch
  }
  if (list) {
    result <- tapply(result$y, result$x, function(z) z[!is.na(z)])
  }
  result
}


#' get info about created/present assays in SE at the given pipeline step
#' @param step string with pipeline step
#' @param data_model single-agent vs combination
#' @param status string return vector of assays created or present at the
#' given step?
#'
#' @keywords utils
#' @return assay
#'
get_assays_per_pipeline_step <-
  function(step,
           data_model,
           status = c("created", "present")) {

    checkmate::assert_choice(step, get_pipeline_steps())
    checkmate::assert_choice(data_model, c("single-agent", "combination"))
    checkmate::assert_choice(status, c("created", "present"))

    fit_se <- if (data_model == "single-agent") {
      "Metrics"
    } else {
      c(
        "excess",
        "all_iso_points",
        "isobolograms",
        "scores",
        "Metrics"
      )
    }
    as_map <- list(
      "create_SE" = c("RawTreated", "Controls"),
      "normalize_SE" = "Normalized",
      "average_SE" = "Averaged",
      "fit_SE" = fit_se
    )

    ass <- if (status == "created") {
      as_map[[step]]
    } else {
      as.character(unlist(as_map[seq_len(which(names(as_map) == step))]))
    }
    ass
  }

#' add intermediate data (qs2 files) for given MAE
#' @param mae \code{MultiAssayExperiment} with dose-response data
#' @param data_dir output directory
#' @param steps character vector with pipeline steps for which
#'              intermediate data should be saved
#'
#' @return \code{NULL}
#'
#' @keywords internal
#'
add_intermediate_data <- function(mae, data_dir, steps = get_pipeline_steps()) {

  checkmate::assert_class(mae, "MultiAssayExperiment")
  checkmate::assert_directory(data_dir, access = "rw")
  checkmate::assert_subset(steps, get_pipeline_steps())

  for (data_type in names(mae)) {
    for (step in steps) {
      as_names <-
        get_assays_per_pipeline_step(
          step,
          data_model(data_type),
          status = "present"
        )
      se <- mae[[data_type]]
      se_subset <- SummarizedExperiment::SummarizedExperiment(
        assays = SummarizedExperiment::assays(se)[as_names],
        rowData = SummarizedExperiment::rowData(se),
        colData = SummarizedExperiment::colData(se),
        metadata = S4Vectors::metadata(se)
      )
      save_intermediate_data(data_dir, step, data_type, se_subset)
    }
  }
}

#' get mae dataset from intermediate data
#'
#' @param data_dir directory with intermediate data
#'
#' @return MAE object
#'
#' @keywords internal
#'
get_mae_from_intermediate_data <- function(data_dir) {

  checkmate::assert_directory(data_dir)

  if (!requireNamespace("qs2", quietly = TRUE)) {
    stop("Package 'qs2' is required to read intermediate data. Please install it.")
  }
  last_step <- tail(get_pipeline_steps(), n = 1)
  s_pattern <- paste0("__", last_step, "\\.qs2$")

  fpaths <- list.files(data_dir, pattern = s_pattern, full.names = TRUE)
  checkmate::assert_true(length(fpaths) > 0)

  sel <- list()

  for (fpath in fpaths) {
    exp_name <- sub(s_pattern, "", basename(fpath))
    sel[[exp_name]] <- qs2::qs_read(fpath)
  }
  MultiAssayExperiment::MultiAssayExperiment(experiments = sel)
}
