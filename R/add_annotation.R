#' get_cell_line_annotation
#'
#' Get cell line annotation data table
#'
#' @param data data.table with cell line identifiers to be matched
#' @param fname string with file name containing the annotation
#' @param fill string indicating how unknown cell lines should be filled in the DB
#' @param annotation_package string with the name of the package containing the annotation,
#'   or \code{NULL} for no package; in that case the identifiers are used as names and the other
#'   annotations are set to \code{fill}. The default is the option \code{gDRcore.annotation_package}
#'   if set, otherwise the optional default annotation package if installed, otherwise \code{NULL}.
#' @return data.table with cell line annotations
#' @keywords annotation
#' @examples
#' data <- data.table::data.table(clid = c("CL1", "CL2", "CL3"))
#' cell_line_annotation <- get_cell_line_annotation(data)
#' @export
#'
get_cell_line_annotation <- function(
    data,
    fname = "cell_lines.csv",
    fill = "unknown",
    annotation_package = get_default_annotation_package()
) {
  checkmate::assert_data_table(data)

  clid <- gDRutils::get_env_identifiers("cellline")

  cell_line_annotation <- read_annotation(annotation_package, "cell_line", fname, data[[clid]])

  if (is.numeric(cell_line_annotation[[clid]])) {
    cell_line_annotation[, (clid) := as.character(get(clid))]
  }

  assert_cell_line_annotation(cell_line_annotation)

  if (NROW(cell_line_annotation) > 0) {
    cmn <- cell_line_annotation[[clid]] %in% as.character(data[[clid]])
    cell_line_annotation <- cell_line_annotation[cmn, ]
  }

  # Handle missing cell lines
  missing_cell_lines <- setdiff(unique(as.character(data[[clid]])), cell_line_annotation[[clid]])
  if (length(missing_cell_lines) > 0) {
    missing_tbl_cell_lines <- data.table::data.table(
      clid = missing_cell_lines,
      CellLineName = missing_cell_lines,
      Tissue = fill,
      ReferenceDivisionTime = NA,
      parental_identifier = fill,
      subtype = fill
    )
    data.table::setnames(missing_tbl_cell_lines, names(cell_line_annotation))
    cell_line_annotation <- rbind(cell_line_annotation, missing_tbl_cell_lines)
  }

  # Fill missing values
  ref_div_time <- gDRutils::get_env_identifiers("cellline_ref_div_time")

  for (col in setdiff(names(cell_line_annotation), ref_div_time)) {
    cell_line_annotation[[col]][is.na(cell_line_annotation[[col]])] <- fill
  }
  cell_line_annotation[, (ref_div_time) := as.numeric(get(ref_div_time))]

  (cell_line_annotation)
}

#' annotate_dt_with_cell_line
#'
#' Annotate cell line data with the provided annotation table
#'
#' @param data data.table with dose-response data
#' @param cell_line_annotation data.table with cell line annotations
#' @param fill string indicating how unknown cell lines should be filled in the DB
#' @return data.table with annotated cell lines
#' @keywords annotation
#' @examples
#' data <- data.table::data.table(
#'    clid = c("CL1", "CL2", "CL3"),
#'    Gnumber = c("D1", "D2", "D3")
#' )
#' cell_line_annotation <- get_cell_line_annotation(data)
#' annotated_metadata <- annotate_dt_with_cell_line(data, cell_line_annotation)
#' @export
#'
annotate_dt_with_cell_line <- function(
    data,
    cell_line_annotation,
    fill = "unknown"
) {
  checkmate::assert_data_table(data)
  assert_cell_line_annotation(cell_line_annotation)
  import_record <- attr(data, "gDR_import", exact = TRUE)

  cellline <- gDRutils::get_env_identifiers("cellline")
  add_clid <- gDRutils::get_header("add_clid")

  checkmate::assert_names(names(cell_line_annotation), must.include = c(cellline, unlist(add_clid)))

  # Remove existing annotations if any
  existing_cols <- intersect(unlist(add_clid), names(data))
  if (length(existing_cols) > 0) {
    data[, (existing_cols) := NULL]
  }

  if (is.numeric(data[[cellline]])) {
    data[, (cellline) := as.character(get(cellline))]
  }
  if (is.numeric(cell_line_annotation[[cellline]])) {
    cell_line_annotation[, (cellline) := as.character(get(cellline))]
  }

  data <- cell_line_annotation[data, on = cellline]

  # Handle missing cell lines
  missing_cell_lines <- setdiff(unique(data[[cellline]]), cell_line_annotation[[cellline]])
  if (length(missing_cell_lines) > 0) {
    missing_tbl_cell_lines <- data.table::data.table(
      clid = missing_cell_lines,
      CellLineName = missing_cell_lines,
      Tissue = fill,
      ReferenceDivisionTime = NA,
      parental_identifier = fill,
      subtype = fill
    )
    data.table::setnames(missing_tbl_cell_lines, names(cell_line_annotation))
    # Fill the annotation into the rows of the missing cell lines, which the join kept
    # with empty annotation; their measurements stay.
    ann_cols <- setdiff(names(missing_tbl_cell_lines), cellline)
    data[missing_tbl_cell_lines, (ann_cols) := mget(paste0("i.", ann_cols)), on = cellline]
  }
  # The joins return a new table, which drops the import record (see merge_data()).
  data.table::setattr(data, "gDR_import", import_record)
  (data)
}

#' get_drug_annotation
#'
#' Get drug annotation data table
#'
#' @param data data.table with drug identifiers to be matched
#' @param fname string with file name containing the annotation
#' @param fill string indicating how unknown drugs should be filled in the DB
#' @param annotation_package string with the name of the package containing the annotation,
#'   or \code{NULL} for no package; in that case the identifiers are used as names and the other
#'   annotations are set to \code{fill}. The default is the option \code{gDRcore.annotation_package}
#'   if set, otherwise the optional default annotation package if installed, otherwise \code{NULL}.
#' @return data.table with drug annotations
#' @keywords annotation
#' @examples
#' data <- data.table::data.table(Gnumber = c("drug1", "drug2", "drug3"))
#' drug_annotation <- get_drug_annotation(data)
#' @export
#'
get_drug_annotation <- function(
    data,
    fname = "drugs.csv",
    fill = "unknown",
    annotation_package = get_default_annotation_package()
) {
  checkmate::assert_data_table(data)

  drug <- unlist(gDRutils::get_env_identifiers(c("drug", "drug2", "drug3"), simplify = FALSE))
  drug_ann_cols <- unlist(gDRutils::get_env_identifiers(c("drug", "drug_name", "drug_moa"), simplify = FALSE))

  drug_annotation <- read_annotation(annotation_package, "drug", fname)

  if (is.numeric(drug_annotation[[drug_ann_cols[["drug"]]]])) {
    drug_annotation[, (drug_ann_cols[["drug"]]) := as.character(get(drug_ann_cols[["drug"]]))]
  }

  assert_drug_annotation(drug_annotation)

  untreated_tag <- gDRutils::get_env_identifiers("untreated_tag")
  all_data_drugs <- setdiff(
    gDRutils::remove_drug_batch(
      as.character(
        unlist(
          data[, intersect(names(data), drug), with = FALSE]
        )
      )
    ),
    untreated_tag
  )
  drug_annotation <- drug_annotation[gDRutils::remove_drug_batch(drug_annotation[[drug_ann_cols[["drug"]]]]) %in%
                                       all_data_drugs]

  # Handle missing drugs
  missing_drugs <- setdiff(unique(all_data_drugs),
                           gDRutils::remove_drug_batch(drug_annotation[[drug_ann_cols[["drug"]]]]))
  if (length(missing_drugs) > 0) {
    missing_tbl_drugs <- data.table::data.table(
      drug = missing_drugs,
      drug_name = missing_drugs,
      drug_moa = fill
    )
    data.table::setnames(missing_tbl_drugs, drug_ann_cols)
    drug_annotation <- rbind(drug_annotation, missing_tbl_drugs)
  }

  (drug_annotation)
}

#' annotate_dt_with_drug
#'
#' Annotate drug data with the provided annotation table
#'
#' @param data data.table with dose-response data
#' @param drug_annotation data.table with drug annotations
#' @param fill string indicating how unknown drugs should be filled in the DB
#' @return data.table with annotated drugs
#' @keywords annotation
#' @examples
#' data <- data.table::data.table(
#'    clid = c("CL1", "CL2", "CL3"),
#'    Gnumber = c("D1", "D2", "D3")
#' )
#' drug_annotation <- get_drug_annotation(data)
#' annotated_metadata <- annotate_dt_with_drug(data, drug_annotation)
#' @export
#'
annotate_dt_with_drug <- function(
    data,
    drug_annotation,
    fill = "unknown"
) {
  checkmate::assert_data_table(data)
  assert_drug_annotation(drug_annotation)
  import_record <- attr(data, "gDR_import", exact = TRUE)

  drug <- unlist(gDRutils::get_env_identifiers(c("drug", "drug2", "drug3"), simplify = FALSE))
  untreated_tag <- gDRutils::get_env_identifiers("untreated_tag")
  drug_name <- unlist(gDRutils::get_env_identifiers(c("drug_name", "drug_name2", "drug_name3"), simplify = FALSE))
  drug_moa <- unlist(gDRutils::get_env_identifiers(c("drug_moa", "drug_moa2", "drug_moa3"), simplify = FALSE))
  drug_idx <- which(drug %in% names(data))

  for (col in drug[drug_idx]) {
    if (is.numeric(data[[col]])) {
      data[, (col) := as.character(get(col))]
    }
  }

  drug_data <- unlist(data[, intersect(names(data), drug), with = FALSE])
  drug_ann_cols <- unlist(gDRutils::get_env_identifiers(c("drug", "drug_name", "drug_moa"), simplify = FALSE))

  if (is.numeric(drug_annotation[[drug_ann_cols[["drug"]]]])) {
    drug_annotation[, (drug_ann_cols[["drug"]]) := as.character(get(drug_ann_cols[["drug"]]))]
  }

  # Remove existing annotations if any
  existing_cols <- intersect(c(drug_name, drug_moa), names(data))
  if (length(existing_cols) > 0) {
    data[, (existing_cols) := NULL]
  }

  # Extract numeric suffixes from column names
  drug_ids <- sub(".*?(\\d+)$", "\\1", names(drug[drug_idx]))
  drug_ids[grepl("^\\d+$", drug_ids)] <- as.numeric(drug_ids[grepl("^\\d+$", drug_ids)])
  drug_ids[grepl("^\\D+$", drug_ids)] <- 1

  drug_identifiers_list <- split(c(drug[drug_idx], drug_name[drug_idx], drug_moa[drug_idx]), drug_ids)
  names(drug_identifiers_list) <- drug[drug_idx]
  drug_identifiers_list <- rev(drug_identifiers_list)

  drugs_treated <- setdiff(drug_data, untreated_tag)
  drugs_treated_wo_batch <- gDRutils::remove_drug_batch(drugs_treated)
  drug_annots_wo_batch <- gDRutils::remove_drug_batch(drug_annotation[[drug[["drug"]]]])
  validated_drugs <- drugs_treated_wo_batch %in% drug_annots_wo_batch
  if (any(!validated_drugs)) {
    missing_tbl_drugs <- data.table::data.table(
      drug = gDRutils::remove_drug_batch(drugs_treated[!validated_drugs]),
      drug_name = drugs_treated[!validated_drugs],
      drug_moa = fill
    )
    data.table::setnames(missing_tbl_drugs, drug_ann_cols)
    drug_annotation <- rbind(drug_annotation, missing_tbl_drugs)
  }

  drug_annotation[[drug[["drug"]]]] <- gDRutils::remove_drug_batch(drug_annotation[[drug[["drug"]]]])
  untrt_drug_annotation <- data.table::data.table(
    drug = untreated_tag, drug_name = untreated_tag, drug_moa = untreated_tag)
  data.table::setnames(untrt_drug_annotation, drug_ann_cols)
  drug_annotation <- unique(rbind(
    untrt_drug_annotation,
    drug_annotation
  ))

  for (drug_idf in names(drug_identifiers_list)) {
    colnames(drug_annotation) <- drug_identifiers_list[[drug_idf]]
    data$batch <- data[[drug_idf]]
    data[[drug_idf]] <- gDRutils::remove_drug_batch(data[[drug_idf]])
    req_col <- c(drug_idf, setdiff(names(data), names(drug_annotation)))
    data.table::setkeyv(drug_annotation, drug_idf)
    data <- drug_annotation[data[, req_col, with = FALSE], on = drug_idf]
    data[[drug_idf]] <- data$batch
    data$batch <- NULL
  }

  # The joins return a new table, which drops the import record (see merge_data()).
  data.table::setattr(data, "gDR_import", import_record)
  (data)
}

#' Retrieve the drug annotation from the annotated dt input
#'
#' @param dt annotated data.table
#'
#' @return data.table with drug annotation
#' @export
#'
#' @keywords annotation
#' @examples
#' dt <- data.table::data.table(Gnumber = "A",
#' DrugName = "drugA",
#' drug_moa = "drug_moa_A")
#' get_drug_annotation_from_dt(dt)
get_drug_annotation_from_dt <- function(dt) {
  checkmate::assert_data_table(dt)

  identifiers <- gDRutils::get_env_identifiers()
  drug_ids <- identifiers[grep("drug", names(identifiers))]
  drug_cols <- Filter(function(el) el %in% names(dt), drug_ids)

  dt_drug <- dt[, unlist(drug_cols), with = FALSE]
  dt_long <- data.table::melt(dt_drug,
                              measure.vars = patterns(gsub("[0-9]",
                                                           ".",
                                                           paste0("^",
                                                                  unlist(drug_cols[c("drug",
                                                                                     "drug_name",
                                                                                     "drug_moa")])))),
                              value.name = unlist(drug_cols[c("drug",
                                                              "drug_name",
                                                              "drug_moa")]))
  dt_long[, "variable" := NULL]
  unique_dt <- unique(dt_long)

  missing_cols <- setdiff(unlist(drug_ids[c("drug", "drug_name", "drug_moa")]), names(unique_dt))
  if (length(missing_cols) > 0) {
    for (col in missing_cols) {
      unique_dt[, (col) := "unknown"]
    }
  }

  unique_dt[!unique_dt[[drug_cols[["drug"]]]] %in% gDRutils::get_env_identifiers("untreated_tag"), ]
}

#' Retrieve the cell line annotation from the annotated dt input
#'
#' @param dt annotated data.table
#'
#' @return data.table with cell line annotation
#' @export
#'
#' @keywords annotation
#' @examples
#' dt <- data.table::data.table(Gnumber = "A",
#' clid = "CL123",
#' CellLineName = "cl name",
#' Tissue = "Bone",
#' parental_identifier = "some cl",
#' subtype = "cortical",
#' ReferenceDivisionTime = 5)
#' get_cellline_annotation_from_dt(dt)
get_cellline_annotation_from_dt <- function(dt) {
  checkmate::assert_data_table(dt)

  cell_cols <- c(gDRutils::get_env_identifiers("cellline"),
                 gDRutils::get_header("add_clid"))

  cell_dt <- dt[, intersect(unlist(cell_cols), names(dt)), with = FALSE]

  missing_cols <- setdiff(unlist(cell_cols), names(cell_dt))
  if (length(missing_cols) > 0) {
    for (col in missing_cols) {
      cell_dt[, (col) := "unknown"]
    }
  }

  unique(cell_dt)
}

#' annotate_se_with_drug
#'
#' Annotate SummarizedExperiment object with drug annotations
#'
#' @param se SummarizedExperiment object containing dose-response data
#' @param drug_annotation data.table with drug annotations
#' @param fill string indicating how unknown drugs should be filled in the DB
#' @return SummarizedExperiment object with annotated drugs
#' @keywords annotation
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'    rowData = data.table::data.table(Gnumber = c("D1", "D2", "D3"))
#' )
#' drug_annotation <- get_drug_annotation(data.table::as.data.table(SummarizedExperiment::rowData(se)))
#' annotated_se <- annotate_se_with_drug(se, drug_annotation)
#' @export
#'
annotate_se_with_drug <- function(
    se,
    drug_annotation,
    fill = "unknown"
) {
  checkmate::assert_class(se, "SummarizedExperiment")
  assert_drug_annotation(drug_annotation)
  checkmate::assert_string(fill)

  data <- data.table::as.data.table(SummarizedExperiment::rowData(se))
  annotated_data <- annotate_dt_with_drug(data, drug_annotation, fill)
  SummarizedExperiment::rowData(se) <- annotated_data
  se
}

#' annotate_mae_with_drug
#'
#' Annotate MultiAssayExperiment object with drug annotations
#'
#' @param mae MultiAssayExperiment object containing dose-response data
#' @param drug_annotation data.table with drug annotations
#' @param fill string indicating how unknown drugs should be filled in the DB
#' @return MultiAssayExperiment object with annotated drugs
#' @keywords annotation
#' @examples
#' mae <- MultiAssayExperiment::MultiAssayExperiment(
#'    experiments = list(exp1 = SummarizedExperiment::SummarizedExperiment(
#'      rowData = data.table::data.table(Gnumber = c("D1", "D2", "D3"))
#'    ))
#' )
#' drug_annotation <- get_drug_annotation(data.table::as.data.table(
#'    SummarizedExperiment::rowData(
#'      MultiAssayExperiment::experiments(mae)[[1]])))
#' annotated_mae <- annotate_mae_with_drug(mae, drug_annotation)
#' @export
#'
annotate_mae_with_drug <- function(
    mae,
    drug_annotation,
    fill = "unknown"
) {
  checkmate::assert_class(mae, "MultiAssayExperiment")
  assert_drug_annotation(drug_annotation)
  checkmate::assert_string(fill)

  for (i in seq_along(MultiAssayExperiment::experiments(mae))) {
    se <- MultiAssayExperiment::experiments(mae)[[i]]
    MultiAssayExperiment::experiments(mae)[[i]] <- annotate_se_with_drug(se, drug_annotation, fill)
  }
  mae
}

#' annotate_se_with_cell_line
#'
#' Annotate the colData of a SummarizedExperiment object with cell line annotations
#'
#' @param se SummarizedExperiment object containing dose-response data
#' @param cell_line_annotation data.table with cell line annotations
#' @param fill string indicating how unknown cell lines should be filled in the DB
#' @return SummarizedExperiment object with annotated cell lines
#' @keywords annotation
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'    colData = data.table::data.table(clid = c("CL1", "CL2", "CL3"))
#' )
#' cell_line_annotation <- get_cell_line_annotation(data.table::as.data.table(SummarizedExperiment::colData(se)))
#' annotated_se <- annotate_se_with_cell_line(se, cell_line_annotation)
#' @export
#'
annotate_se_with_cell_line <- function(
    se,
    cell_line_annotation,
    fill = "unknown"
) {
  checkmate::assert_class(se, "SummarizedExperiment")
  assert_cell_line_annotation(cell_line_annotation)
  checkmate::assert_string(fill)

  data <- data.table::as.data.table(SummarizedExperiment::colData(se))
  annotated_data <- annotate_dt_with_cell_line(data, cell_line_annotation, fill)
  SummarizedExperiment::colData(se) <- S4Vectors::DataFrame(annotated_data, row.names = colnames(se),
                                                            check.names = FALSE)
  se
}

#' annotate_mae_with_cell_line
#'
#' Annotate MultiAssayExperiment object with cell line annotations
#'
#' @param mae MultiAssayExperiment object containing dose-response data
#' @param cell_line_annotation data.table with cell line annotations
#' @param fill string indicating how unknown cell lines should be filled in the DB
#' @return MultiAssayExperiment object with annotated cell lines
#' @keywords annotation
#' @examples
#' mae <- MultiAssayExperiment::MultiAssayExperiment(
#'    experiments = list(exp1 = SummarizedExperiment::SummarizedExperiment(
#'      colData = data.table::data.table(clid = c("CL1", "CL2", "CL3"))
#'    ))
#' )
#' cell_line_annotation <- get_cell_line_annotation(data.table::as.data.table(
#'    SummarizedExperiment::colData(
#'      MultiAssayExperiment::experiments(mae)[[1]])))
#' annotated_mae <- annotate_mae_with_cell_line(mae, cell_line_annotation)
#' @export
#'
annotate_mae_with_cell_line <- function(
    mae,
    cell_line_annotation,
    fill = "unknown"
) {
  checkmate::assert_class(mae, "MultiAssayExperiment")
  assert_cell_line_annotation(cell_line_annotation)
  checkmate::assert_string(fill)

  for (i in seq_along(MultiAssayExperiment::experiments(mae))) {
    se <- MultiAssayExperiment::experiments(mae)[[i]]
    MultiAssayExperiment::experiments(mae)[[i]] <- annotate_se_with_cell_line(se, cell_line_annotation, fill)
  }
  mae
}

#' Assert cell line annotation
#'
#' Validates that the cell line annotation data.table has the required columns.
#'
#' @param cell_line_annotation data.table with cell line annotations
#' @keywords internal
assert_cell_line_annotation <- function(cell_line_annotation) {
  checkmate::assert_data_table(cell_line_annotation)
  required_cell_line_cols <- unlist(gDRutils::get_env_identifiers(
    c("cellline", "cellline_name", "cellline_tissue", "cellline_ref_div_time",
      "cellline_parental_identifier", "cellline_subtype"), simplify = FALSE), use.names = FALSE)
  checkmate::assert_names(names(cell_line_annotation), must.include = required_cell_line_cols)
}

#' Assert drug annotation
#'
#' Validates that the drug annotation data.table has the required columns.
#'
#' @param drug_annotation data.table with drug annotations
#' @keywords internal
assert_drug_annotation <- function(drug_annotation) {
  checkmate::assert_data_table(drug_annotation)
  required_drug_cols <- unlist(gDRutils::get_env_identifiers(
    c("drug", "drug_name", "drug_moa"), simplify = FALSE), use.names = FALSE)
  checkmate::assert_names(names(drug_annotation), must.include = required_drug_cols)
}

#' Default annotation package
#'
#' Returns the option \code{gDRcore.annotation_package} if set, otherwise the optional default
#' annotation package if installed, otherwise \code{NULL}, which means no annotation package.
#'
#' @return string with the package name or \code{NULL}
#' @keywords internal
get_default_annotation_package <- function() {
  annotation_package <- getOption("gDRcore.annotation_package")
  # the optional default annotation package is not listed in DESCRIPTION; its name is
  # kept in a variable so that R CMD check does not ask for it to be declared
  internal_package <- "gDRinternal"
  if (is.null(annotation_package) && requireNamespace(internal_package, quietly = TRUE)) {
    annotation_package <- internal_package
  }
  annotation_package
}

#' Read the annotation
#'
#' Reads the cell line or drug annotation from an annotation package. The optional default
#' annotation package provides the functions \code{get_cell_line_annotations()} and
#' \code{get_drug_annotations()}; any other package provides the file \code{fname} in its
#' \code{annotation_data} directory. Without a package, returns an empty table with the
#' annotation columns, which the callers fill from the identifiers in the data.
#'
#' @param annotation_package string with the package name, or \code{NULL} for no package
#' @param type string, \code{"cell_line"} or \code{"drug"}
#' @param fname string with the name of the annotation file
#' @param ids character vector of cell line identifiers, passed to the optional default
#'   annotation package
#' @return data.table with the annotation
#' @keywords internal
read_annotation <- function(annotation_package, type, fname, ids = NULL) {
  checkmate::assert_string(annotation_package, null.ok = TRUE)
  checkmate::assert_choice(type, c("cell_line", "drug"))
  checkmate::assert_string(fname)

  if (is.null(annotation_package)) {
    futile.logger::flog.info(
      paste("No annotation package: %s names are the identifiers and the other annotations are filled in,",
            "unless the input data give them"),
      gsub("_", " ", type)
    )
    return(empty_annotation(type))
  }
  if (!requireNamespace(annotation_package, quietly = TRUE)) {
    stop(sprintf("the annotation package '%s' is not installed", annotation_package))
  }

  if (annotation_package == "gDRinternal") {
    if (type == "cell_line") {
      getExportedValue(annotation_package, "get_cell_line_annotations")(ids)
    } else {
      getExportedValue(annotation_package, "get_drug_annotations")()
    }
  } else {
    path <- system.file("annotation_data", fname, package = annotation_package)
    if (!nzchar(path)) {
      stop(sprintf("the annotation package '%s' has no file 'annotation_data/%s'", annotation_package, fname))
    }
    data.table::fread(path, header = TRUE)
  }
}

#' Empty annotation table
#'
#' @param type string, \code{"cell_line"} or \code{"drug"}
#' @return data.table with no rows and the annotation columns, in the order used by
#'   \code{get_cell_line_annotation()} and \code{get_drug_annotation()}
#' @keywords internal
empty_annotation <- function(type) {
  checkmate::assert_choice(type, c("cell_line", "drug"))
  ids <- if (type == "cell_line") {
    c("cellline", "cellline_name", "cellline_tissue", "cellline_ref_div_time",
      "cellline_parental_identifier", "cellline_subtype")
  } else {
    c("drug", "drug_name", "drug_moa")
  }
  cols <- unlist(gDRutils::get_env_identifiers(ids, simplify = FALSE), use.names = FALSE)
  annotation <- rep(list(character(0)), length(cols))
  names(annotation) <- cols
  annotation <- data.table::as.data.table(annotation)
  if (type == "cell_line") {
    ref_div_time <- gDRutils::get_env_identifiers("cellline_ref_div_time")
    annotation[, (ref_div_time) := numeric(0)]
  }
  annotation
}

#' Annotation given in the input data
#'
#' Collects the annotation that the input data carry for each cell line or drug: the annotation
#' columns present in the data, without empty values (\code{NA}, \code{""} or \code{fill}).
#' Drugs are collected from every drug position (\code{Gnumber}, \code{Gnumber_2},
#' \code{Gnumber_3}) without the batch, and the untreated tags are left out. When an identifier
#' has more than one value in a column, the first is kept with a warning.
#'
#' @param data data.table with the input data
#' @param type string, \code{"cell_line"} or \code{"drug"}
#' @param fill string used for unknown annotation, which counts as empty
#' @return data.table with the identifier and the annotation columns found in the data, one row
#'   per identifier, or \code{NULL} if the data carry no annotation
#' @keywords internal
input_annotation <- function(data, type, fill = "unknown") {
  checkmate::assert_data_table(data)
  checkmate::assert_choice(type, c("cell_line", "drug"))
  checkmate::assert_string(fill)

  ann_cols <- names(empty_annotation(type))
  id_col <- ann_cols[[1]]
  if (type == "cell_line") {
    present <- ann_cols %in% names(data)
    if (!present[[1]] || !any(present[-1])) {
      return(NULL)
    }
    long <- data[, ann_cols[present], with = FALSE]
  } else {
    positions <- list(c("drug", "drug_name", "drug_moa"),
                      c("drug2", "drug_name2", "drug_moa2"),
                      c("drug3", "drug_name3", "drug_moa3"))
    parts <- lapply(positions, function(position) {
      cols <- unlist(gDRutils::get_env_identifiers(position, simplify = FALSE), use.names = FALSE)
      present <- cols %in% names(data)
      if (!present[[1]] || !any(present[-1])) {
        return(NULL)
      }
      part <- data[, cols[present], with = FALSE]
      data.table::setnames(part, ann_cols[present])
      part
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts) == 0) {
      return(NULL)
    }
    long <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
    long[, (id_col) := gDRutils::remove_drug_batch(as.character(get(id_col)))]
    long <- long[!get(id_col) %in% gDRutils::get_env_identifiers("untreated_tag")]
  }
  long[, (id_col) := as.character(get(id_col))]
  long <- long[!is.na(get(id_col)) & nzchar(get(id_col))]

  value_cols <- setdiff(names(long), id_col)
  out <- data.table::data.table(unique(long[[id_col]]))
  data.table::setnames(out, id_col)
  for (col in value_cols) {
    values <- unique(long[!is.na(get(col)) & !trimws(as.character(get(col))) %in% c("", fill),
                          c(id_col, col), with = FALSE])
    conflicted <- unique(values[[id_col]][duplicated(values[[id_col]])])
    if (length(conflicted) > 0) {
      warning(sprintf("the input gives more than one %s for %s; the first is kept",
                      col, toString(utils::head(conflicted, 5))), call. = FALSE)
    }
    values <- values[!duplicated(values[[id_col]])]
    out <- values[out, on = id_col]
  }
  data.table::setcolorder(out, c(id_col, value_cols))
  out
}

#' Put the annotation of the input data over an annotation table
#'
#' For each cell line or drug, a value that the input data give replaces the value of the
#' annotation table, and an identifier the table lacks gets a row with the input values, its
#' identifier as name and \code{fill} for the other annotations. A name that differs from the one
#' in the annotation table is logged.
#'
#' @param annotation data.table with cell line or drug annotations
#' @param input data.table returned by \code{input_annotation()}, or \code{NULL}
#' @param type string, \code{"cell_line"} or \code{"drug"}
#' @param fill string indicating how unknown annotations are filled
#' @return data.table with the annotation
#' @keywords internal
prefer_input_annotation <- function(annotation, input, type, fill = "unknown") {
  checkmate::assert_data_table(annotation)
  checkmate::assert_data_table(input, null.ok = TRUE)
  checkmate::assert_choice(type, c("cell_line", "drug"))
  checkmate::assert_string(fill)
  if (is.null(input) || NROW(input) == 0) {
    return(annotation)
  }

  ann_cols <- names(empty_annotation(type))
  id_col <- ann_cols[[1]]
  name_col <- ann_cols[[2]]
  ref_div_time <- gDRutils::get_env_identifiers("cellline_ref_div_time")
  annotation <- data.table::copy(annotation)
  annotation[, (id_col) := as.character(get(id_col))]
  key <- if (type == "drug") gDRutils::remove_drug_batch(annotation[[id_col]]) else annotation[[id_col]]

  missing_ids <- setdiff(input[[id_col]], key)
  if (length(missing_ids) > 0) {
    added <- data.table::data.table(missing_ids, missing_ids)
    data.table::setnames(added, c(id_col, name_col))
    for (col in setdiff(ann_cols, c(id_col, name_col, ref_div_time))) {
      added[, (col) := fill]
    }
    annotation <- rbind(annotation, added, fill = TRUE)
    key <- c(key, missing_ids)
  }

  idx <- match(key, input[[id_col]])
  for (col in setdiff(names(input), id_col)) {
    new <- input[[col]][idx]
    use <- which(!is.na(new))
    if (length(use) == 0) {
      next
    }
    if (col == ref_div_time) {
      annotation[, (col) := as.numeric(get(col))]
      data.table::set(annotation, use, col, as.numeric(new[use]))
      next
    }
    annotation[, (col) := as.character(get(col))]
    new <- as.character(new)
    if (col == name_col) {
      old <- annotation[[col]][use]
      differ <- !is.na(old) & old != key[use] & old != new[use]
      if (any(differ)) {
        futile.logger::flog.info(
          "The input names %s for %s differ from the annotation; the input names are kept",
          toString(utils::head(new[use][differ], 5)), toString(utils::head(key[use][differ], 5))
        )
      }
    }
    data.table::set(annotation, use, col, new[use])
  }
  annotation
}
