# Objects with custom column names, built from a renamed raw table, and read in a fresh session.

test_that("a raw table renamed with rename_role_columns goes through the pipeline under a scope of its names", {
  set.seed(2)
  raw <- data.table::as.data.table(gDRtestData::prepareMergedData(
    gDRtestData::create_synthetic_cell_lines()[2:4, ], gDRtestData::create_synthetic_drugs()[2:4, ], 0
  ))
  roles <- list(drug_name = "drug_label", cellline_name = "line_label", concentration = "dose")
  renamed <- gDRutils::rename_role_columns(raw, roles)
  run <- function(x) {
    suppressWarnings(suppressMessages(runDrugResponseProcessingPipeline(x, nested_confounders = "Barcode")))
  }
  ref <- run(raw)[["single-agent"]]
  got <- gDRutils::with_identifiers(roles, run(renamed))[["single-agent"]]
  expect_identical(gDRutils::get_env_identifiers(), gDRutils::get_default_identifiers())
  expect_identical(gDRutils::get_SE_identifiers(got)[names(roles)], roles)

  defaults <- gDRutils::get_default_identifiers()[names(roles)]
  for (assay in c("Averaged", "Metrics")) {
    ref_dt <- gDRutils::convert_se_assay_to_dt(ref, assay)
    got_dt <- gDRutils::convert_se_assay_to_dt(got, assay)
    present <- names(roles)[unlist(roles) %in% names(got_dt)]
    expect_false(any(unlist(defaults) %in% names(got_dt)), info = assay)
    data.table::setnames(got_dt, unlist(roles[present]), unlist(defaults[present]))
    expect_equal(got_dt[, names(ref_dt), with = FALSE], ref_dt, info = assay)
  }
})


test_that("a worker in a fresh R session reads a custom-named object with the object's names", {
  skip_on_cran()
  se <- gDRutils::get_synthetic_data("finalMAE_small")[["single-agent"]]
  custom <- .with_custom_identifiers(se, list(drug_name = "drug_label", cellline_name = "line_label"))
  serial <- gDRutils::convert_se_assay_to_dt(custom, "Averaged")
  expect_true(all(c("drug_label", "line_label") %in% names(serial)))
  from_worker <- BiocParallel::bplapply(
    1L, function(i, se) gDRutils::convert_se_assay_to_dt(se, "Averaged"),
    se = custom, BPPARAM = BiocParallel::SnowParam(workers = 1L)
  )[[1L]]
  expect_equal(from_worker, serial)
})
