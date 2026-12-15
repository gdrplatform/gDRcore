options(gDRcore.annotation_package = "gDRtestData")

# raw single-agent data of a stored object, without any unit information
.raw_small <- function() {
  convert_mae_to_raw_data(gDRutils::get_synthetic_data("finalMAE_small"))
}

.drugs_of <- function(dt) {
  setdiff(unique(dt[[gDRutils::get_env_identifiers("drug")]]), gDRutils::get_env_identifiers("untreated_tag"))
}

.units_table <- function(drugs, unit = "nM", source = "declared", level = "run") {
  data.frame(drug = drugs, unit = unit, source = source, level = level, stringsAsFactors = FALSE)
}

.run <- function(x, ...) {
  suppressMessages(suppressWarnings(runDrugResponseProcessingPipeline(x, ...)))
}

# the warnings of class gDR_units_assumed that an expression gives
.assumed_warnings <- function(expr) {
  got <- list()
  withCallingHandlers(
    suppressMessages(expr),
    warning = function(w) {
      if (inherits(w, "gDR_units_assumed")) {
        got[[length(got) + 1L]] <<- w
      }
      invokeRestart("muffleWarning")
    }
  )
  got
}


test_that("set_import_units puts the units into the import record, and checks them", {
  dt <- data.table::data.table(Gnumber = c("G1", "G2"), Concentration = c(1, 2))
  units <- data.frame(drug = c("G1", "G2"), unit = c("nM", "µM"), source = c("declared", "assumed"),
                      level = c("well", "assumed"))
  out <- set_import_units(dt, units)
  expect_identical(out, dt)
  record <- attr(dt, "gDR_import", exact = TRUE)
  expect_s3_class(record$units, "data.frame")
  expect_false(data.table::is.data.table(record$units))
  expect_identical(record$units$unit, c("nM", "uM"))
  expect_identical(record$units$level, c("well", "assumed"))
  expect_null(record$units_warned)

  # the rest of the record is kept
  data.table::setattr(dt, "gDR_import", list(gDRimport = "1.0.0", files = data.frame(role = "results")))
  set_import_units(dt, units)
  expect_identical(attr(dt, "gDR_import")$gDRimport, "1.0.0")
  expect_identical(attr(dt, "gDR_import")$files$role, "results")

  # NULL takes the units out again
  set_import_units(dt, NULL)
  expect_null(attr(dt, "gDR_import")$units)

  # data without a treated drug has a table of units without rows: a valid record, nothing to warn about
  set_import_units(dt, units[0, ])
  expect_identical(NROW(attr(dt, "gDR_import")$units), 0L)
  expect_no_warning(warn_assumed_units(dt))
  expect_error(set_import_units(dt, list(drug = "G1", unit = "nM")), "data.frame")

  expect_error(set_import_units(dt, units[, c("drug", "unit")]), "must include")
  expect_error(set_import_units(dt, transform(units, source = "guessed")), "unknown source")
  expect_error(set_import_units(dt, transform(units, unit = "furlong")), "furlong")
  expect_error(set_import_units(dt, transform(units, drug = "G1")), "one row for each drug")
})


test_that("warn_assumed_units warns once, with a class, naming the drugs that were assumed", {
  dt <- data.table::data.table(Gnumber = c("G1", "G2", "G3"), Concentration = 1)
  set_import_units(dt, .units_table(c("G1", "G2", "G3"), "uM", c("declared", "assumed", "assumed"),
                                    c("well", "assumed", "assumed")))
  w <- .assumed_warnings(warn_assumed_units(dt))
  expect_length(w, 1L)
  expect_s3_class(w[[1]], "gDR_units_assumed")
  expect_s3_class(w[[1]], "warning")
  expect_identical(w[[1]]$drugs, c("G2", "G3"))
  expect_match(conditionMessage(w[[1]]), "'G2', 'G3'", fixed = TRUE)
  expect_false(grepl("G1", conditionMessage(w[[1]]), fixed = TRUE))
  expect_match(conditionMessage(w[[1]]), "assumed, not declared")
  expect_match(conditionMessage(w[[1]]), "per well, per drug, per plate or by argument")

  # the record is marked: a second call does not warn again
  expect_true(attr(dt, "gDR_import")$units_warned)
  expect_length(.assumed_warnings(warn_assumed_units(dt)), 0L)
  # new units reset the mark
  set_import_units(dt, .units_table("G2", "uM", "assumed", "assumed"))
  expect_length(.assumed_warnings(warn_assumed_units(dt)), 1L)
})


test_that("warn_assumed_units gives no warning for declared or read units, or for a table without units", {
  dt <- data.table::data.table(Gnumber = c("G1", "G2"), Concentration = 1)
  expect_no_warning(warn_assumed_units(dt))
  expect_null(attr(dt, "gDR_import"))

  set_import_units(dt, data.frame(drug = c("G1", "G2"), unit = c("nM", "ng/mL"),
                                  source = c("declared", "read"), level = c("well", "file")))
  expect_length(.assumed_warnings(warn_assumed_units(dt)), 0L)
  expect_no_warning(warn_assumed_units(dt))
})


test_that("the warning names at most ten drugs and counts the others", {
  drugs <- sprintf("G%02d", 1:13)
  dt <- data.table::data.table(Gnumber = drugs, Concentration = 1)
  set_import_units(dt, .units_table(drugs, "uM", "assumed", "assumed"))
  w <- .assumed_warnings(warn_assumed_units(dt))
  expect_length(w, 1L)
  expect_match(conditionMessage(w[[1]]), "'G10' and 3 more", fixed = TRUE)
  expect_false(grepl("G11", conditionMessage(w[[1]]), fixed = TRUE))
  expect_length(w[[1]]$drugs, 13L)
})


test_that("the units survive annotate_dt_with_cell_line, annotate_dt_with_drug and cleanup_metadata", {
  skip_if_not_installed("gDRtestData")
  dt <- .raw_small()
  units <- .units_table(.drugs_of(dt), c("nM", "uM")[seq_along(.drugs_of(dt)) %% 2L + 1L], "declared", "well")
  set_import_units(dt, units)
  expected <- attr(dt, "gDR_import", exact = TRUE)
  expect_identical(expected$units$unit, units$unit)

  cl <- annotate_dt_with_cell_line(data.table::copy(dt), get_cellline_annotation_from_dt(dt))
  expect_identical(attr(cl, "gDR_import", exact = TRUE), expected)
  dr <- annotate_dt_with_drug(data.table::copy(dt), get_drug_annotation_from_dt(dt))
  expect_identical(attr(dr, "gDR_import", exact = TRUE), expected)
  cleaned <- suppressMessages(cleanup_metadata(data.table::copy(dt)))
  expect_identical(attr(cleaned, "gDR_import", exact = TRUE), expected)
})


test_that("the units survive merge_data", {
  skip_if_not_installed("gDRimport")
  td <- gDRimport::get_test_data()
  l_tbl <- purrr::quietly(gDRimport::load_data)(gDRimport::manifest_path(td),
                                                gDRimport::template_path(td),
                                                gDRimport::result_path(td))$result
  data <- data.table::setDT(l_tbl$data)
  treatments <- data.table::setDT(l_tbl$treatments)
  manifest <- data.table::setDT(l_tbl$manifest)
  drugs <- setdiff(unique(treatments$Gnumber), c(gDRutils::get_env_identifiers("untreated_tag"), NA, ""))
  units <- .units_table(drugs, "nM", "declared", "run")
  set_import_units(data, units)
  expected <- attr(data, "gDR_import", exact = TRUE)
  expect_identical(expected$units$drug, drugs)

  merged <- purrr::quietly(merge_data)(manifest, treatments, data)$result
  expect_identical(attr(merged, "gDR_import", exact = TRUE), expected)
  expect_identical(attr(merged, "gDR_import", exact = TRUE)$units$unit, rep("nM", length(drugs)))
})


test_that("create_SE stores the units of the import with set_drug_units, on every experiment", {
  raw <- convert_mae_to_raw_data(gDRutils::get_synthetic_data("finalMAE_combo_matrix_small"))
  drugs <- .drugs_of(raw)
  drugs <- sort(unique(c(drugs, setdiff(raw$Gnumber_2, gDRutils::get_env_identifiers("untreated_tag")))))
  expect_gt(length(drugs), 1L)
  units <- .units_table(drugs, c("nM", "ng/mL", rep("uM", length(drugs)))[seq_along(drugs)],
                        "declared", "drug_table")
  set_import_units(raw, units)
  mae <- .run(raw)
  expect_gt(length(names(mae)), 1L)

  for (e in names(mae)) {
    se <- mae[[e]]
    got <- gDRutils::get_drug_units(se)
    expect_no_warning(gDRutils::get_drug_units(se))
    expect_identical(unique(got$unit_source), "declared")
    expect_identical(got$unit, units$unit[match(got$drug, units$drug)])
    # a drug of one experiment that another experiment has too has the same record
    expect_true(all(got$drug %in% drugs))
  }
  all_got <- data.table::rbindlist(lapply(names(mae), function(e) gDRutils::get_drug_units(mae[[e]])))
  expect_identical(NROW(all_got[, data.table::uniqueN(unit), by = drug][V1 > 1L]), 0L)

  # where each unit came from is in the provenance of the import
  prov <- gDRutils::get_SE_provenance(mae[[1]])$steps$import$settings$units
  expect_identical(prov$drug, units$drug)
  expect_identical(unique(prov$level), "drug_table")
  expect_identical(prov$source, rep("declared", NROW(units)))
})


test_that("create_SE stores a drug without an entry as uM, assumed, and records nothing it was not given", {
  raw <- .raw_small()
  drugs <- .drugs_of(raw)
  expect_gt(length(drugs), 1L)
  # only the first drug has a unit
  set_import_units(raw, .units_table(drugs[1], "nM", "declared", "well"))
  se <- .run(raw)[[1]]
  got <- gDRutils::get_drug_units(se)
  expect_no_warning(gDRutils::get_drug_units(se))
  expect_identical(got[drug == drugs[1], unit], "nM")
  expect_identical(got[drug == drugs[1], unit_source], "declared")
  expect_true(all(got[drug != drugs[1], unit] == "uM"))
  expect_true(all(got[drug != drugs[1], unit_source] == "assumed"))
})


test_that("a table without units gives every drug uM, assumed, and no warning on the way", {
  raw <- .raw_small()
  expect_null(attr(raw, "gDR_import", exact = TRUE))
  mae <- NULL
  w <- .assumed_warnings(mae <- runDrugResponseProcessingPipeline(raw))
  expect_length(w, 0L)
  got <- gDRutils::get_drug_units(mae[[1]])
  expect_true(all(got$unit == "uM"))
  expect_true(all(got$unit_source == "assumed"))
})


test_that("a time-course experiment stores the units too", {
  tc_name <- gDRutils::get_supported_experiments("time-course")
  concs <- c(0.01, 0.1, 1, 10)
  layout <- rbind(
    data.table::data.table(Gnumber = "vehicle", Concentration = 0, replicate = 1:4),
    data.table::CJ(Gnumber = c("DrugA", "DrugB"), Concentration = concs, replicate = 1:2)
  )
  layout[, `:=`(WellRow = LETTERS[seq_len(.N)], WellColumn = "1", DrugName = Gnumber,
                drug_moa = "unknown", clid = "CL1", CellLineName = "CL1", Barcode = "PLATE1")]
  input_dt <- layout[, .(Duration = seq(0, 72, 12)), by = names(layout)]
  potency <- c(vehicle = Inf, DrugA = 0.1, DrugB = 1)
  input_dt[, ReadoutValue := 1000 * 2 ^ (Duration / 24 *
                                           (1 - Concentration / (Concentration + potency[Gnumber])))]
  input_dt[, replicate := NULL]
  set_import_units(input_dt, .units_table(c("DrugA", "DrugB"), c("nM", "ng/mL"), "declared", "drug_table"))

  w <- .assumed_warnings(mae <- .tc_quiet(suppressMessages(runDrugResponseProcessingPipeline(
    input_dt, nested_confounders = "Barcode", periods = list(early = c(0, 48), late = c(48, 96))
  ))))
  expect_length(w, 0L)
  expect_identical(names(mae), tc_name)
  got <- gDRutils::get_drug_units(mae[[tc_name]])
  expect_no_warning(gDRutils::get_drug_units(mae[[tc_name]]))
  expect_setequal(got$drug, c("DrugA", "DrugB"))
  expect_identical(got[drug == "DrugA", unit], "nM")
  expect_identical(got[drug == "DrugB", unit], "ng/mL")
  expect_true(all(got$unit_source == "declared"))
})


test_that("units are metadata: Normalized, Averaged and Metrics do not depend on them", {
  raw <- .raw_small()
  plain <- .run(data.table::copy(raw))
  nm <- data.table::copy(raw)
  set_import_units(nm, .units_table(.drugs_of(nm), "nM", "declared", "run"))
  with_units <- .run(nm)
  for (assay in c("Normalized", "Averaged", "Metrics")) {
    expect_identical(
      gDRutils::convert_mae_assay_to_dt(with_units, assay),
      gDRutils::convert_mae_assay_to_dt(plain, assay),
      info = assay
    )
  }
  expect_true(all(gDRutils::get_drug_units(with_units[[1]])$unit == "nM"))
})


test_that("the pipeline warns once for assumed units unless the import has warned", {
  raw <- .raw_small()
  drugs <- .drugs_of(raw)

  # assumed units, import not warned: one warning for the whole pipeline
  set_import_units(raw, .units_table(drugs, "uM", "assumed", "assumed"))
  w <- .assumed_warnings(runDrugResponseProcessingPipeline(raw))
  expect_length(w, 1L)
  expect_identical(sort(w[[1]]$drugs), sort(drugs))

  # the import warned already
  suppressWarnings(warn_assumed_units(raw))
  expect_true(attr(raw, "gDR_import")$units_warned)
  expect_length(.assumed_warnings(runDrugResponseProcessingPipeline(raw)), 0L)

  # declared units
  set_import_units(raw, .units_table(drugs, "nM", "declared", "run"))
  expect_length(.assumed_warnings(runDrugResponseProcessingPipeline(raw)), 0L)

  # a stored object processed again is not warned about
  mae <- .run(raw)
  expect_length(.assumed_warnings(runDrugResponseProcessingPipeline(mae)), 0L)
})


test_that("the units a drug has in one slot or the other are the same: the slot swap needs no change", {
  # drug 2 is treated while slot 1 is untreated, and the two drugs have different units
  mae0 <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")
  raw <- convert_mae_to_raw_data(mae0)
  untreated <- gDRutils::get_env_identifiers("untreated_tag")[1]
  d1 <- "G00005"
  d2 <- "G00026"
  expect_true(all(c(d1, d2) %in% c(raw$Gnumber, raw$Gnumber_2)))

  # move the single-agent arm of drug 2 to slot 2, with slot 1 untreated: drug 2 is treated while
  # slot 1 is not (create_SE() swaps the slots of such rows)
  arm2 <- raw$Gnumber == d2 & raw$Gnumber_2 %in% untreated
  expect_gt(sum(arm2), 0L)
  for (p in list(c("Gnumber", "Gnumber_2"), c("DrugName", "DrugName_2"), c("drug_moa", "drug_moa_2"),
                 c("Concentration", "Concentration_2"))) {
    tmp <- raw[[p[1]]][arm2]
    data.table::set(raw, i = which(arm2), j = p[1], value = raw[[p[2]]][arm2])
    data.table::set(raw, i = which(arm2), j = p[2], value = tmp)
  }
  expect_gt(NROW(raw[Gnumber %in% untreated & Gnumber_2 == d2 & Concentration_2 > 0]), 0L)
  expect_true(all(raw$Concentration[arm2] == 0))

  units <- .units_table(c(d1, d2), c("uM", "ng/mL"), "declared", "drug_table")
  set_import_units(raw, units)
  mae <- .run(raw)
  expect_gt(length(names(mae)), 0L)
  # the arm of drug 2 alone came out of the swap in the first slot of the single-agent experiment
  sa <- SummarizedExperiment::rowData(mae[[gDRutils::get_supported_experiments("sa")]])
  expect_true(d2 %in% sa[[gDRutils::get_env_identifiers("drug")]])
  for (e in names(mae)) {
    se <- mae[[e]]
    got <- gDRutils::get_drug_units(se)
    expect_true(d2 %in% got$drug, info = e)
    expect_identical(got[drug == d2, unit], "ng/mL", info = e)
    expect_identical(got[drug == d2, unit_source], "declared", info = e)
    if (d1 %in% got$drug) {
      expect_identical(got[drug == d1, unit], "uM", info = e)
    }
    expect_no_warning(gDRutils::get_drug_units(se))
  }

  # the same data with the two drugs swapped between the slots gives the same units
  swapped <- data.table::copy(raw)
  swap_cols <- list(c("Gnumber", "Gnumber_2"), c("DrugName", "DrugName_2"), c("drug_moa", "drug_moa_2"),
                    c("Concentration", "Concentration_2"))
  for (p in swap_cols) {
    tmp <- swapped[[p[1]]]
    data.table::set(swapped, j = p[1], value = swapped[[p[2]]])
    data.table::set(swapped, j = p[2], value = tmp)
  }
  expect_false(identical(swapped$Gnumber, raw$Gnumber))
  mae_swapped <- .run(swapped)
  for (e in names(mae_swapped)) {
    got <- gDRutils::get_drug_units(mae_swapped[[e]])
    expect_identical(got[drug == d2, unit], "ng/mL", info = e)
    expect_identical(got[drug == d1, unit], "uM", info = paste(e, "drug 1"))
  }
})


test_that("the raw data round trip keeps the units, with their sources", {
  raw <- .raw_small()
  drugs <- .drugs_of(raw)
  expect_gt(length(drugs), 1L)
  mae <- .run(raw)
  # set the units of the stored object: declared, read and converted
  se <- mae[[1]]
  se <- gDRutils::set_drug_units(se, stats::setNames("nM", drugs[1]), source = "declared")
  se <- gDRutils::set_drug_units(se, stats::setNames("ng/mL", drugs[2]), source = "read")
  mae[[1]] <- se

  back <- convert_mae_to_raw_data(mae)
  record <- attr(back, "gDR_import", exact = TRUE)
  expect_identical(record$units[record$units$drug == drugs[1], "unit"], "nM")
  expect_identical(record$units[record$units$drug == drugs[2], "source"], "read")
  expect_identical(unique(record$units$level), "stored")
  one <- convert_se_to_raw_data(mae[[1]])
  expect_identical(attr(one, "gDR_import", exact = TRUE)$units, record$units)

  # reprocessing the table or the stored object gives the same record
  for (again in list(.run(back), .run(mae))) {
    expect_identical(
      gDRutils::get_drug_units(again[[1]]),
      gDRutils::get_drug_units(mae[[1]])
    )
  }
})


test_that("the raw data of an object without a unit record carries none", {
  mae <- gDRutils::get_synthetic_data("finalMAE_small")
  expect_null(attr(convert_mae_to_raw_data(mae), "gDR_import", exact = TRUE))
  expect_null(attr(convert_se_to_raw_data(mae[[1]]), "gDR_import", exact = TRUE))
})


test_that("experiments that disagree on the unit of a drug are refused, equal units and sources merge", {
  u <- function(unit, source = "declared") {
    data.frame(drug = c("G1", "G2"), unit = unit, source = source, level = "stored",
               converted_from = NA_character_, stringsAsFactors = FALSE)
  }
  expect_null(.merge_stored_units(list(NULL, NULL)))
  expect_identical(.merge_stored_units(list(u("nM"), NULL, u("nM")))$unit, c("nM", "nM"))
  expect_error(.merge_stored_units(list(u("nM"), u(c("nM", "uM")))), "more than one concentration unit")
  # assumed in one experiment is assumed
  merged <- .merge_stored_units(list(u("uM", "declared"), u("uM", "assumed")))
  expect_identical(merged$source, c("assumed", "assumed"))
})


test_that("a unit record of a newer schema is not copied", {
  se <- .run(.raw_small())[[1]]
  S4Vectors::metadata(se)$drug_units$schema_version <- 2L
  expect_error(.units_of_se(se), "update gDRutils and gDRcore")
})
