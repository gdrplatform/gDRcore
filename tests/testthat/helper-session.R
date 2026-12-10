# Helpers for tests that check what a function does to the session identifiers
# (the one list per R session behind gDRutils::get_env_identifiers()).

# The identifiers the session points at while a guarded call runs. They differ from the
# defaults, so that a function that resets the session to the defaults is caught too.
.GUARD_SESSION_IDS <- list(cellline = "CellID", drug = "DrugID", drug_name = "DrugLabel")

# Expect that evaluating `code` leaves the session identifiers as they were before it.
#
# The session is pointed at `ids` first and put back afterwards, whatever `code` does, so a
# leak fails one expectation instead of the rest of the file. To guard the error path wrap the
# call: expect_session_unchanged(expect_error(f(bad_input))).
expect_session_unchanged <- function(code, ids = .GUARD_SESSION_IDS) {
  gDRutils::local_identifiers(ids)
  before <- gDRutils::get_env_identifiers(simplify = FALSE)
  value <- force(code)
  after <- gDRutils::get_env_identifiers(simplify = FALSE)

  changed <- names(before)[!vapply(
    names(before), function(k) identical(before[[k]], after[[k]]), logical(1)
  )]
  describe <- function(x) paste(x, collapse = "/")
  testthat::expect(
    length(changed) == 0L,
    sprintf(
      "the session identifiers changed: %s",
      paste(sprintf("%s: %s -> %s", changed,
                    vapply(changed, function(k) describe(before[[k]]), character(1)),
                    vapply(changed, function(k) describe(after[[k]]), character(1))),
            collapse = "; ")
    )
  )
  invisible(value)
}

# The same SE with the columns of the identifiers in `ids` (a named list: identifier key ->
# new column name) renamed, and its stored identifiers saying so.
.with_custom_identifiers <- function(se, ids) {
  # standardize_se() resets the session as a side effect; put it back when this returns
  gDRutils::local_identifiers(gDRutils::get_env_identifiers(simplify = FALSE))
  stored <- gDRutils::get_SE_identifiers(se)
  stored[names(ids)] <- ids
  se <- suppressWarnings(gDRutils::set_SE_identifiers(se, stored))
  suppressWarnings(gDRutils::standardize_se(se, use_default = FALSE))
}

# The single-agent SE of finalMAE_prism, as an SE that stores its own identifiers: the cell line and
# duration columns are renamed, and the untreated tag is "ctrl" (a second drug column holds it), so
# that it disagrees with a session on the defaults. Rename the cell line and Duration columns of the
# PRISM table to .PRISM_CUSTOM_COLUMNS too.
.PRISM_CUSTOM_COLUMNS <- c(clid = "CellID", Duration = "Dur_h")
.prism_se_with_own_identifiers <- function() {
  se <- MultiAssayExperiment::experiments(gDRutils::get_synthetic_data("finalMAE_prism"))[["single-agent"]]
  drug2 <- gDRutils::get_SE_identifiers(se, "drug2", simplify = TRUE)
  SummarizedExperiment::rowData(se)[[drug2]] <- "ctrl"
  stored <- gDRutils::get_SE_identifiers(se)
  stored[["untreated_tag"]] <- "ctrl"
  se <- suppressWarnings(gDRutils::set_SE_identifiers(se, stored))
  .with_custom_identifiers(se, list(cellline = "CellID", duration = "Dur_h"))
}
