#' merge_data
#'
#' Merge all the input data into a single data.table
#'
#' @param manifest a data.table with a manifest info
#' @param treatments a data.table with a treaatments info
#' @param data a data.table with a raw data info
#' @param cell_line_annotation optional data.table with cell line annotations;
#'   if NULL (default), they are read with \code{get_cell_line_annotation()}
#' @param drug_annotation optional data.table with drug annotations;
#'   if NULL (default), they are read with \code{get_drug_annotation()}
#'
#' @examples
#' td <- gDRimport::get_test_data()
#' l_tbl <- gDRimport::load_data(
#'   manifest_file = gDRimport::manifest_path(td),
#'   df_template_files = gDRimport::template_path(td),
#'   results_file = gDRimport::result_path(td)
#' )
#' merge_data(
#'   l_tbl$manifest,
#'   l_tbl$treatments,
#'   l_tbl$data
#' )
#'
#' @return a data.table with merged data and metadata.
#' @keywords merge_data
#' @export
#'
merge_data <- function(manifest, treatments, data,
                       cell_line_annotation = NULL,
                       drug_annotation = NULL) {
  # Assertions:
  checkmate::assert_data_table(manifest)
  checkmate::assert_data_table(treatments)
  checkmate::assert_data_table(cell_line_annotation, null.ok = TRUE)
  checkmate::assert_data_table(drug_annotation, null.ok = TRUE)
  checkmate::assert_data_table(data)

  futile.logger::flog.info("Merging data")

  # first unify capitalization in the headers of treatments with manifest
  duplicated_col <-
    setdiff(colnames(treatments)[toupper(colnames(treatments)) %in%
                                   toupper(colnames(manifest))],
            colnames(treatments)[colnames(treatments) %in% colnames(manifest)])
  for (m_col in duplicated_col) {
    colnames(treatments)[colnames(treatments) == m_col] <-
      colnames(manifest)[toupper(m_col) == toupper(colnames(manifest))]
    futile.logger::flog.trace(
      "Header %s in templates corrected to match case with manifest",
      m_col
    )
  }

  # merge manifest and treatment files first
  identifiers <- gDRutils::validate_identifiers(manifest, req_ids = "barcode")
  m_ids <- identifiers[["template"]]
  t_ids <- gDRutils::validate_identifiers(treatments, req_ids = "drug")[["template"]]

  manifest_cp <- data.table::setkeyv(data.table::copy(manifest), m_ids)
  treatments_cp <- data.table::setkeyv(data.table::copy(treatments), t_ids)

  df_metadata <- manifest_cp[treatments_cp, allow.cartesian = TRUE]

  futile.logger::flog.info(
    "Merging the metadata (manifest and treatment files)"
  )

  # sort out duplicate metadata columns
  duplicated_col <- setdiff(
    intersect(colnames(manifest), colnames(treatments)),
    c(m_ids, t_ids)
  )
  for (m_col in duplicated_col) {
    alt_col <- setdiff(grep(m_col, names(df_metadata), value = TRUE), m_col)

    is_empty_col <- function(col) {
      is.na(col) | col %in% c("", "-")
    }


    df_metadata[[m_col]] <-
      ifelse(is_empty_col(df_metadata[[m_col]]), df_metadata[[alt_col]],
      df_metadata[[m_col]])

    df_metadata[[alt_col]] <-
      ifelse(is_empty_col(df_metadata[[alt_col]]), df_metadata[[m_col]],
             df_metadata[[alt_col]])

    if (!identical(df_metadata[[m_col]], df_metadata[[alt_col]])) {
      warning(sprintf(
        "Merge data: metadata field %s found in both the manifest
        and some templates with inconsistent values;
        values in template supersede the ones in the manifest", m_col
      ))
    }

    df_metadata[, (alt_col) := NULL]
  }

  # check for the expected columns
  expected_headers <- identifiers[["cellline"]]
  headersOK <- expected_headers %in% colnames(df_metadata)
  if (any(!headersOK)) {
    headers <- paste(expected_headers[!headersOK], collpase = " ; ")
    stop(
      sprintf(
        "df_metadata does not contains all expected headers: %s required",
        headers
      )
    )
  }

  # remove wells not labeled
  drug_id <- identifiers[["drug"]]
  df_metadata_trimmed <-
    df_metadata[which(!is.na(df_metadata[, drug_id, with = FALSE])), ]
  futile.logger::flog.warn(
    "%i well loaded, %i wells discarded for lack of annotation,
    %i data point selected\n",
    NROW(data),
    sum(is.na(df_metadata[, drug_id, with = FALSE])),
    NROW(df_metadata_trimmed)
  )

  df_metadata_trimmed <- df_metadata_trimmed[stats::complete.cases(
    mget(expected_headers))]

  # clean up the metadata
  cleanedup_metadata <- cleanup_metadata(df_metadata_trimmed,
                                          cell_line_annotation = cell_line_annotation,
                                          drug_annotation = drug_annotation)
  # should not happen
  stopifnot(NROW(cleanedup_metadata) == NROW(df_metadata_trimmed))

  # The metadata and the data are joined on WellColumn, so it needs the same type on both sides:
  # templates read from TSV files keep it as an integer, templates read from xlsx files have it
  # as character, and the data have it as an integer.
  if ("WellColumn" %in% names(cleanedup_metadata)) {
    cleanedup_metadata$WellColumn <- as.character(cleanedup_metadata$WellColumn)
  }
  data$WellColumn <- as.character(data$WellColumn)

  # Merge Data and Metadata
  # NOTE: If 'Duration' (or other cols) exists in both, data.table[data] keeps the
  # metadata version as 'col' and the data version as 'i.col'.
  # For time-course data, the raw data Duration is the source of truth.

  df_merged <- cleanedup_metadata[data, on = c(identifiers[["barcode"]],
                                               identifiers[["well_position"]])]

  # Handle column collisions (specifically Duration for time-course)
  dur_col <- gDRutils::get_env_identifiers("duration")
  i_dur_col <- paste0("i.", dur_col)

  if (i_dur_col %in% names(df_merged)) {
    # Overwrite the metadata duration with the raw data duration
    df_merged[[dur_col]] <- df_merged[[i_dur_col]]
    df_merged[, (i_dur_col) := NULL]
  }

  if (NROW(df_merged) != NROW(data)) {
    # need to identify issue and output relevant warning
    futile.logger::flog.warn(
      "merge_data: Not all results have been matched with treatments;
      merged table is smaller than data table"
    )
  }
  if (NROW(df_merged) != NROW(df_metadata)) {
    # need to identify issue and print relevant warning
    futile.logger::flog.warn(
      "merge_data: Not all treatments have been matched with results;
      merged table is smaller than metadata table"
    )
  }

  # remove wells not labeled
  df_raw_data <-
    df_merged[which(!is.na(df_merged[, drug_id, with = FALSE])), ]

  # reorder the columns
  df_raw_data <- order_result_df(df_raw_data)

  # keep the record of the input files that gDRimport attached to the results
  data.table::setattr(df_raw_data, "gDR_import", attr(data, "gDR_import", exact = TRUE))

  return(df_raw_data)
}
