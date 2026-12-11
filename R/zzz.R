
patterns <- NULL

#' onload function
#'
#' @param libname library name
#' @param pkgname package name
#' @noRd
.onLoad <- function(libname, pkgname) {
  # scientific notation was disabled due to the problem with unit tests
  options(scipen = 999)

  cores <- Sys.getenv("NUM_CORES")
  # based on https://github.com/Bioconductor/BiocParallel/issues/98
  if (.Platform$OS.type != "windows" && cores != "") {
    BiocParallel::register(
      BiocParallel::MulticoreParam(workers = as.numeric(cores)),
      default = TRUE
    )
  } else {
    BiocParallel::register(
      BiocParallel::SerialParam(),
      default = TRUE
    )
  }
  # data.table compatible
  utils::assignInNamespace("patterns", data.table:::patterns, ns = pkgname)
  utils::globalVariables(
    c(
      ".",
      "..cotrt_var",
      "..present_ref_cols",
      "..y",
      "bliss_score",
      "column",
      "conc_key",
      "CorrectedReadout",
      "cotrt_value",
      "Duration",
      "has_series",
      "hsa_score",
      "isDay0",
      "LogFoldChange",
      "normalization_type",
      "partner",
      "partner_conc",
      "period",
      "priority1",
      "priority2",
      "rate",
      "rate_0_plate",
      "ratio",
      "ReadoutValue",
      "ReadoutValue_T0",
      "record_id",
      "ref_row",
      "rn",
      "RV",
      "smooth",
      "x",
      "x_0",
      "x.N"
    ),
    pkgname)

  .register_fit_fns()
}


# The fits this package exports (synergy and the PRISM fit), announced to the gDRutils registry so
# that a caller can list what is available instead of hardcoding it.
# Registration is by name, so nothing is loaded here beyond the entry itself.
#' @keywords internal
.register_fit_fns <- function() {
  if (!isTRUE(.fit_fn_registry_available())) {
    return(invisible(NULL))
  }
  gDRutils::register_fit_fn("bliss_fit_fn", package = "gDRcore",
                            data_type = "combination")
  gDRutils::register_fit_fn("hss_fit_fn", package = "gDRcore",
                            data_type = "combination")
  gDRutils::register_fit_fn("musyc_fit_fn", package = "gDRcore",
                            data_type = "combination")
  gDRutils::register_fit_fn("prism_fit_fn", package = "gDRcore",
                            data_type = "single-agent")
  invisible(NULL)
}


# gDRutils is a hard dependency, but the registry arrived in 1.11.24 and the
# DESCRIPTION floor is lower. Registering is an optional extra, so an older
# gDRutils should mean no catalogue rather than a package that will not load.
#' @keywords internal
.fit_fn_registry_available <- function() {
  exists("register_fit_fn", envir = asNamespace("gDRutils"), inherits = FALSE)
}
