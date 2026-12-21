#' @examples
#'
#' td <- gDRimport::get_test_data()
#' l_tbl <- gDRimport::load_data(
#'   manifest_file = gDRimport::manifest_path(td),
#'   df_template_files = gDRimport::template_path(td),
#'   results_file = gDRimport::result_path(td)
#' )
#' imported_data <- merge_data(
#'   l_tbl$manifest,
#'   l_tbl$treatments,
#'   l_tbl$data
#' )
#'
#' se <- purrr::quietly(create_SE)(imported_data, data_type = "single-agent")
#'
#'
#' @export
#' @rdname runDrugResponseProcessingPipelineFxns
#'
create_SE <- function(df_,
                      data_type,
                      readout = "ReadoutValue",
                      nested_identifiers = NULL,
                      nested_confounders = intersect(names(df_), gDRutils::get_env_identifiers("barcode")),
                      override_untrt_controls = NULL,
                      import_info = attr(df_, "gDR_import", exact = TRUE),
                      units = import_info[["units"]],
                      input_identifiers = attr(df_, "gDR_input_identifiers", exact = TRUE)) {

  # Assertions:
  checkmate::assert_multi_class(df_, c("data.table", "DataFrame"))
  checkmate::assert_string(data_type)
  checkmate::assert_string(readout)
  checkmate::assert_character(nested_identifiers, null.ok = TRUE)
  checkmate::assert_character(nested_confounders, null.ok = TRUE)
  checkmate::assert_vector(override_untrt_controls, null.ok = TRUE)
  checkmate::assert_list(import_info, null.ok = TRUE)
  checkmate::assert_class(units, "data.frame", null.ok = TRUE)
  checkmate::assert_list(input_identifiers, types = "character", names = "unique", null.ok = TRUE)

  # the time-course path for the types of the group of time-course, see .in_time_course_group()
  is_time_course <- .in_time_course_group(data_type)

  if (length(nested_confounders) == 0) {
    nested_confounders <- NULL
  }

  if (is.null(nested_identifiers)) {
    nested_identifiers <-
      get_default_nested_identifiers(df_)[[data_model(data_type)]]
  }

  untreated_tag <- gDRutils::get_env_identifiers("untreated_tag")

  nested_keys <- intersect(c(nested_identifiers, nested_confounders, "record_id"),
                           names(df_))
  identifiers <- gDRutils::get_env_identifiers()
  Keys <- identify_keys(df_, nested_keys, override_untrt_controls, identifiers)

  # Masked wells leave the data here, so count them for the provenance first.
  masked <- list(n_wells = 0L)
  if (identifiers$masked_tag %chin% colnames(df_)) {
    masked <- .summarize_masked(df_, identifiers)
    df_ <- df_[!get(identifiers$masked_tag)]
    df_[, (identifiers$masked_tag) := NULL]
  }

  # Remove background value from readout (at least 1e-10 to avoid artefactual
  # normalized values).
  if (any("BackgroundValue" == colnames(df_))) {
    df_[, CorrectedReadout := pmax(.SD[[readout]] - df_$BackgroundValue, 1e-10)]
  } else {
    df_[, CorrectedReadout := .SD[[readout]]]
  }

  # overwrite "drug", "drug_name", "drug_moa"
  # with "untreated" if "concentration2" == 0
  if (any(gDRutils::get_env_identifiers("concentration2") == colnames(df_))) {
    id_cols <- c("drug", "drug_name", "drug_moa", "concentration")
    cols1 <- unlist(gDRutils::get_env_identifiers(id_cols, simplify = FALSE))
    cols2 <- unlist(gDRutils::get_env_identifiers(paste0(id_cols, "2"), simplify = FALSE))
    drug1_col <- cols1[["drug"]]
    drug2_col <- cols2[["drug2"]]
    conc2_col <- cols2[["concentration2"]]

    combo_idx <- df_[[conc2_col]] > 0 & !is.na(df_[[drug2_col]])

    if (any(combo_idx) && !is_time_course) {
      freq_counts <- df_[combo_idx, .N, by = c(drug1_col)]

      df_[, priority1 := freq_counts[.(df_[[drug1_col]]), on = drug1_col, x.N]]
      df_[, priority2 := freq_counts[.(df_[[drug2_col]]), on = drug1_col, x.N]]
      df_[is.na(priority1), priority1 := 0]
      df_[is.na(priority2), priority2 := 0]

      swap_idx <- which(
        combo_idx &
          (
            (df_$priority1 < df_$priority2) |
              (df_$priority1 == df_$priority2 & df_[[drug1_col]] > df_[[drug2_col]])
          )
      )

      if (length(swap_idx) > 0) {
        temp <- df_[swap_idx, .SD, .SDcols = cols1]
        df_[swap_idx, (cols1) := df_[swap_idx, .SD, .SDcols = cols2]]
        df_[swap_idx, (cols2) := temp]
      }

      df_[, c("priority1", "priority2") := NULL]
    }

    single_agent_idx <-
      df_[[gDRutils::get_env_identifiers("concentration2")]] %in% 0
    drug_cols <- c("drug", "drug_name", "drug_moa")
    drug2_var <- intersect(
      unlist(gDRutils::get_env_identifiers(
        paste0(drug_cols, "2"), simplify = FALSE)
      ),
      colnames(df_)
    )
    df_[single_agent_idx, (drug2_var) := untreated_tag[1]]
  }


  df_[, (names(df_)) := lapply(.SD, function(x) {
    if (is.character(x)) {
      replace(x, x %in% untreated_tag, untreated_tag[1])
    } else {
      x
    }
  }), .SDcols = names(df_)]

  # Identify treatments, conditions, and experiment metadata.
   md <- gDRutils::split_SE_components(df_, nested_keys = Keys$nested_keys)

  coldata <- md$condition_md
  rowdata <- md$treatment_md
  exp_md <- md$experiment_md

  mapping_entries <- .create_mapping_factors(rowdata, coldata)

  refs <- .map_references(mapping_entries, rowData_colnames = colnames(rowdata))
  emptyRefs <- all(is.null(unlist(refs)))
  trt_conditions <- names(refs)
  sa_conditions <- unique(unname(unlist(refs)))

  trt_conditions <- as.numeric(trt_conditions)
  if (is_time_course) {
    trt_conditions <- seq_len(NROW(mapping_entries))
    sa_conditions <- c()
  }

  treated <- mapping_entries[trt_conditions, ]
  # not all entries are mapped on trt_conditions or sa_conditions
  #   --> untreated should be mapped explicitely to avoid issues with treatments
  #       being considered as untreated in specific combination cases
  untreated <- mapping_entries[map_untreated(mapping_entries), ]
  ## Map controls.

  controls <- list(untrt_Endpoint = "untrt_Endpoint", Day0 = "Day0")

  ctl_maps <- gDRutils::loop(controls, function(ctl_type) {
    map_df(
      treated,
      untreated,
      override_untrt_controls = override_untrt_controls,
      ref_cols = Keys[[ctl_type]],
      ref_type = ctl_type
    )
  })

  ## Combine all controls with respective treatments.
  # Merge raw data back with groupings.
  dfs <- mapping_entries[df_, on = c(colnames(rowdata), colnames(coldata)), allow.cartesian = TRUE]
  data.table::setkey(dfs, rn)

  ## The mapping_entries contain all exhaustive combinations of treatments
  ## and cells. Not all conditions will actually exist in the data, so filter
  ## out those that do not exist.

  untreated_rn <- unique(unlist(ctl_maps))
  treated_rows <- which(treated$rn %in% dfs$rn)

  treated <- treated[treated_rows, ]
  untreated <- dfs[dfs$rn %in% untreated_rn, ]

  data_fields <- c(md$data_fields, "row_id", "col_id", "swap_sa")

  # Pre-compute values used identically in every iteration.
  duration_col <- gDRutils::get_env_identifiers("duration")
  # a time-course control reading belongs to a time: its Duration travels with it
  untrt_cols <- intersect(
    c("CorrectedReadout", "record_id", nested_confounders,
      if (is_time_course) duration_col),
    names(dfs)
  )
  empty_untrt <- data.table::data.table(CorrectedReadout = NA, isDay0 = FALSE)
  empty_day0 <- data.table::data.table(CorrectedReadout = NA, isDay0 = FALSE)

  # Pre-filter day0 rows (duration == 0) once.
  if (duration_col %in% names(untreated)) {
    day0_eligible_rn <- untreated[get(duration_col) %in% 0, "rn"][[1L]]
  } else {
    day0_eligible_rn <- character(0)
  }

  # Index untreated by rn for fast subsetting.
  data.table::setkey(untreated, rn)

  untrt_map <- ctl_maps[["untrt_Endpoint"]]
  day0_map <- ctl_maps[["Day0"]]

  out <- vector("list", length = NROW(treated))
  out <- gDRutils::loop(seq_len(NROW(treated)), function(i) {

    trt <- treated$rn[i]

    trt_df <- dfs[trt]
    row_id <- unique(trt_df[["row_id"]])
    refs_df <- dfs[refs[[trt]]]

    if (!is_time_course) {
      trt_df <- validate_mapping(trt_df, refs_df, nested_confounders)
    }

    selected_columns <- names(trt_df) %in% data_fields
    trt_df <- trt_df[, selected_columns, with = FALSE]

    # Override the row_id of the references.
    trt_df$row_id <- row_id

    untrt_ref <- untrt_map[[trt]]
    untrt_df <- untreated[.(untrt_ref[1]), untrt_cols, with = FALSE, nomatch = NULL]
    if (NROW(untrt_df) == 0) {
      untrt_df <- data.table::copy(empty_untrt)
    } else {
      untrt_df$isDay0 <- FALSE
    }

    day0_ref <- day0_map[[trt]]
    day0_rn <- intersect(day0_ref, day0_eligible_rn)
    day0_df <- if (length(day0_rn) > 0) {
      untreated[.(day0_rn), untrt_cols, with = FALSE, nomatch = NULL]
    } else {
      data.table::data.table()
    }
    if (NROW(day0_df) == 0) {
      day0_df <- data.table::copy(empty_day0)
    } else {
      day0_df$isDay0 <- TRUE
    }

    ctl_df <- data.table::rbindlist(list(UntrtReadout = untrt_df,
                                         Day0Readout = day0_df),
                                    fill = TRUE,
                                    idcol = "control_type")
    ctl_df[is.na(isDay0), isDay0 := FALSE]

    row_id <- unique(trt_df$row_id)
    col_id <- unique(trt_df$col_id)
    if (length(row_id) != 1L || length(col_id) != 1L) {
      stop(sprintf("non-unique row_ids: '%s' and col_ids: '%s'",
                   toString(row_id), toString(col_id)))
    }
    ctl_df$row_id <- row_id
    ctl_df$col_id <- col_id

    list(ctl_df = ctl_df,
         trt_df = trt_df)
  })

  trt_out <- rbindParallelList(out, "trt_df")
  ctl_out <- rbindParallelList(out, "ctl_df")

  trt_keep <- !colnames(trt_out) %in% c("row_id", "col_id")
  ctl_keep <- !colnames(ctl_out) %in% c("row_id", "col_id")

  trt_mat <- BumpyMatrix::splitAsBumpyMatrix(
    trt_out[, trt_keep, drop = FALSE],
    row = trt_out$row_id, col = trt_out$col_id
  )
  ctl_mat <- BumpyMatrix::splitAsBumpyMatrix(
    ctl_out[, ctl_keep, drop = FALSE],
    row = ctl_out$row_id, col = ctl_out$col_id
  )
  matsL <- list(RawTreated = trt_mat, Controls = ctl_mat)

  # Filter out to 'treated' conditions only.
  trt_rowdata <- rowdata[rownames(trt_mat), , drop = FALSE]
  stopifnot(NROW(trt_rowdata) > 0)
  stopifnot(NROW(trt_rowdata) == length(unique(trt_out$row_id)))

  se <- SummarizedExperiment::SummarizedExperiment(assays = matsL,
    colData = coldata[match(colnames(trt_mat), rownames(coldata)), ],
    rowData = trt_rowdata,
    metadata = list())

  # Capture important values in experiment metadata.
  se <- gDRutils::set_SE_identifiers(se, identifiers)
  se <- gDRutils::set_SE_experiment_metadata(se, exp_md)
  se <- gDRutils::set_SE_keys(se, lapply(Keys, sort))
  if (!is.null(input_identifiers)) {
    S4Vectors::metadata(se)$input_identifiers <- input_identifiers
  }

  # the unit of each drug, keyed by the drug (never by the slot), on every experiment
  se <- .store_drug_units(se, units, .drugs_of_rows(SummarizedExperiment::rowData(se)))

  # the list of input files can be long, so the import step gets a larger limit
  if (!is.null(import_info)) {
    se <- gDRutils::record_processing_step(se, "import", settings = import_info, max_bytes = 1e6)
  }
  gDRutils::record_processing_step(
    se, "create",
    settings = list(
      data_type = data_type,
      readout = readout,
      nested_identifiers = nested_identifiers,
      nested_confounders = nested_confounders,
      override_untrt_controls = override_untrt_controls,
      masked = masked
    )
  )
}


#' Count the masked wells that create_SE() drops
#'
#' @param df_ data.table of wells with a logical masked column.
#' @param identifiers list of gDR identifiers.
#' @return list with the number of dropped wells (masked or with a missing flag),
#'   the number of drug x cell line pairs they belong to, and the count per cell
#'   line when that list is small.
#' @keywords internal
#' @noRd
.summarize_masked <- function(df_, identifiers) {
  flag <- as.logical(df_[[identifiers$masked_tag]])
  # create_SE() keeps only rows where the flag is FALSE, so a missing flag drops the
  # well as well; count those separately
  is_masked <- is.na(flag) | flag
  out <- list(n_wells = sum(is_masked))
  if (any(is.na(flag))) out$n_flag_missing <- sum(is.na(flag))
  if (out$n_wells == 0L) return(out)

  drug_col <- intersect(identifiers$drug, colnames(df_))
  cl_col <- intersect(identifiers$cellline, colnames(df_))
  if (length(drug_col) == 0L || length(cl_col) == 0L) return(out)

  drugs <- df_[[drug_col[1L]]][is_masked]
  lines <- df_[[cl_col[1L]]][is_masked]
  out$n_pairs <- NROW(unique(data.table::data.table(drugs, lines)))
  by_cell_line <- table(as.character(lines))
  by_cell_line <- stats::setNames(as.integer(by_cell_line), names(by_cell_line))
  if (as.numeric(utils::object.size(by_cell_line)) <= 4096) out$by_cell_line <- by_cell_line
  out
}


#' @keywords internal
validate_mapping <- function(trt_df, refs_df, nested_confounders) {

  if (!is.null(nested_confounders)) {
    matching_confounders <- refs_df[[nested_confounders]] %in% unique(trt_df[[nested_confounders]])
    if (any(matching_confounders)) {
      refs_df <- refs_df[matching_confounders, ]
    }
  }

  drug_id <- gDRutils::get_env_identifiers("drug")
  drug2_id <- gDRutils::get_env_identifiers("drug2")
  conc2 <- gDRutils::get_env_identifiers("concentration2")
  untrt_tag <- gDRutils::get_env_identifiers("untreated_tag")
  trt_df <- rbind(
    trt_df,
    refs_df[
      refs_df[[drug_id]] %in%
        c(unique(c(trt_df[[drug_id]], trt_df[[drug2_id]])), untrt_tag),
    ]
  )

  # Swap concentrations for single-agent with drug2
  if (any(conc2 == colnames(trt_df))) {
    swap_idx <- trt_df[[drug_id]] %in%
      setdiff(unique(trt_df[[drug2_id]]), untrt_tag)
    trt_df[swap_idx, "swap_sa"] <- TRUE
  }
  trt_df
}
