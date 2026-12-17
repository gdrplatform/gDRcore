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

# the MAE with only the named experiments
.keep_experiments <- function(mae, experiments) {
  suppressMessages(suppressWarnings(mae[, , experiments]))
}

# the drugs of the rows of an experiment or of a raw table, in either slot
.drugs_in <- function(x) {
  df <- if (inherits(x, "SummarizedExperiment")) SummarizedExperiment::rowData(x) else x
  sort(.drugs_of_rows(df))
}

# the unit table that gDRutils::get_drug_units() gives for an experiment, as a named vector
.stored_units <- function(se) {
  got <- gDRutils::get_drug_units(se)
  stats::setNames(got$unit, got$drug)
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


test_that("set_import_units applies the rules of the stored record to converted_from at import", {
  dt <- data.table::data.table(Gnumber = c("G1", "G2", "G3"), Concentration = 1)
  units <- function(source, converted_from) {
    data.frame(drug = c("G1", "G2", "G3"), unit = "nM", source = source, level = "run",
               converted_from = converted_from, stringsAsFactors = FALSE)
  }
  # a converted unit keeps the unit it had: the column is missing, or empty for the drug
  no_column <- units(c("converted", "declared", "declared"), NA_character_)[, -5L]
  expect_error(set_import_units(dt, no_column),
               "source 'converted' without 'converted_from' for drug\\(s\\) 'G1'")
  expect_error(set_import_units(dt, units(c("declared", "converted", "converted"), c(NA, "uM", NA))),
               "source 'converted' without 'converted_from' for drug\\(s\\) 'G3'")
  # no other source has one
  expect_error(set_import_units(dt, units("declared", c("uM", NA, NA))),
               "'converted_from' for drug\\(s\\) 'G1', whose source is not 'converted'")
  expect_error(set_import_units(dt, units(c("read", "assumed", "declared"), c(NA, "uM", "pM"))),
               "'converted_from' for drug\\(s\\) 'G2', 'G3', whose source is not 'converted'")
  # the drugs are named up to ten
  many <- data.table::data.table(Gnumber = sprintf("G%02d", 1:12), Concentration = 1)
  expect_error(
    set_import_units(many, data.frame(drug = many$Gnumber, unit = "nM", source = "converted", level = "run")),
    "'G10' and 2 more"
  )

  # the valid forms pass: a converted unit with its origin, and no origin for the other sources
  ok <- set_import_units(dt, units(c("converted", "declared", "read"), c("uM", NA, NA)))
  expect_identical(attr(ok, "gDR_import")$units$converted_from, c("uM", NA, NA))
  set_import_units(dt, units("assumed", NA_character_))
  expect_identical(attr(dt, "gDR_import")$units$source, rep("assumed", 3L))
  set_import_units(dt, units("declared", NA_character_)[, -5L])
  expect_null(attr(dt, "gDR_import")$units$converted_from)
  # a table that is refused keeps the record of the table unchanged
  expect_error(set_import_units(dt, no_column))
  expect_identical(attr(dt, "gDR_import")$units$source, rep("declared", 3L))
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


test_that("a table without units stores no record, so that gDRutils keeps warning about the assumed unit", {
  raw <- .raw_small()
  expect_null(attr(raw, "gDR_import", exact = TRUE))
  mae <- NULL
  w <- .assumed_warnings(mae <- runDrugResponseProcessingPipeline(raw))
  expect_length(w, 0L)
  for (e in names(mae)) {
    expect_null(S4Vectors::metadata(mae[[e]])[["drug_units"]], info = e)
  }

  # the object reads as one stored before units were recorded: uM, assumed, with the warning of gDRutils
  reset <- tryCatch(utils::getFromNamespace(".reset_units_warning", "gDRutils"), error = function(e) NULL)
  skip_if(is.null(reset), "gDRutils has no way to reset the once-per-session warning")
  reset()
  got <- NULL
  expect_warning(got <- gDRutils::get_drug_units(mae[[1]]), class = "gDR_units_assumed")
  expect_true(all(got$unit == "uM"))
  expect_true(all(got$unit_source == "assumed"))
  reset()
})


test_that("an object without a unit record stays without one when it is processed again", {
  # a stored object that predates units, with one experiment or with two
  for (name in c("finalMAE_small", "finalMAE_combo_matrix_small")) {
    mae <- gDRutils::get_synthetic_data(name)
    again <- .run(mae)
    expect_identical(names(again), names(mae), info = name)
    for (e in names(again)) {
      expect_null(S4Vectors::metadata(again[[e]])[["drug_units"]], info = paste(name, e))
    }
    expect_null(attr(convert_mae_to_raw_data(again), "gDR_import", exact = TRUE), info = name)
  }

  # an experiment of the result that the input did not have is without a record too
  mae <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")
  combo <- gDRutils::get_supported_experiments("combo")
  again <- .run(.keep_experiments(mae, combo))
  expect_gt(length(setdiff(names(again), combo)), 0L)
  for (e in names(again)) {
    expect_null(S4Vectors::metadata(again[[e]])[["drug_units"]], info = e)
  }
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
  set_import_units(raw, .units_table(drugs, "uM", "declared", "run"))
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


test_that("a unit record of a newer schema is refused by the reader of gDRutils, not by gDRcore", {
  raw <- .raw_small()
  set_import_units(raw, .units_table(.drugs_of(raw), "nM", "declared", "run"))
  se <- .run(raw)[[1]]
  S4Vectors::metadata(se)$drug_units$schema_version <- 2L
  expect_error(.units_of_se(se), "update gDRutils")

  # the schema that gDRutils reads is the one gDRcore reads: a record that the reader accepts is
  # copied whatever its schema_version, because gDRcore does not look at it
  drugs <- .drugs_in(se)
  read_any <- function(se, drugs = NULL) {
    data.table::data.table(drug = drugs, unit = "nM", unit_source = "declared", converted_from = NA_character_)
  }
  testthat::local_mocked_bindings(get_drug_units = read_any, .package = "gDRutils")
  got <- .units_of_se(se)
  expect_identical(got$drug, drugs)
  expect_identical(unique(got$unit), "nM")
  expect_identical(unique(got$level), "stored")
})


test_that("the stored record is read for the drugs it lists without using up the warning of gDRutils", {
  reset <- tryCatch(utils::getFromNamespace(".reset_units_warning", "gDRutils"), error = function(e) NULL)
  skip_if(is.null(reset), "gDRutils has no way to reset the once-per-session warning")
  mae <- gDRutils::get_synthetic_data("finalMAE_small")
  se <- mae[[1]]
  drugs <- .drugs_in(se)
  expect_gt(length(drugs), 2L)
  expect_null(.units_of_se(se))

  # a record that lists two of the drugs of the object, one as converted
  se <- gDRutils::set_drug_units(se, stats::setNames("nM", drugs[1L]))
  se <- gDRutils::set_drug_units(se, stats::setNames("uM", drugs[2L]), source = "converted", converted_from = "nM")
  reset()
  got <- NULL
  expect_length(.assumed_warnings(got <- .units_of_se(se)), 0L)
  expect_setequal(got$drug, drugs[1:2])
  got <- got[match(drugs[1:2], got$drug), ]
  expect_identical(got$unit, c("nM", "uM"))
  expect_identical(got$source, c("declared", "converted"))
  expect_identical(got$converted_from, c(NA, "nM"))
  expect_identical(unique(got$level), "stored")
  # the drugs that the record does not list stay out, and the getter warns for them still
  expect_false(any(drugs[-(1:2)] %in% got$drug))
  expect_length(.assumed_warnings(gDRutils::get_drug_units(se)), 1L)

  # the record of a subset lists drugs that the object does not have: they stay out
  reset()
  rd <- SummarizedExperiment::rowData(se)
  col <- gDRutils::get_SE_identifiers(se, "drug", simplify = TRUE)
  sub <- se[rd[[col]] %in% drugs[1L], ]
  expect_length(.assumed_warnings(got <- .units_of_se(sub)), 0L)
  expect_identical(got$drug, drugs[1L])
  reset()
})


test_that("reprocessing an MAE after an experiment was dropped keeps one unit for each drug", {
  sa <- gDRutils::get_supported_experiments("sa")
  combo <- gDRutils::get_supported_experiments("combo")
  raw <- convert_mae_to_raw_data(gDRutils::get_synthetic_data("finalMAE_combo_matrix_small"))
  drugs <- .drugs_in(raw)
  expect_gt(length(drugs), 3L)
  units <- stats::setNames(rep(c("nM", "ng/mL", "uM", "pM", "mg/mL"), length.out = length(drugs)), drugs)
  set_import_units(raw, .units_table(drugs, units, "declared", "drug_table"))
  mae <- .run(raw)
  expect_setequal(names(mae), c(sa, combo))

  # the combination experiment alone: the split makes the single-agent experiment again, with the
  # drugs of its own, which are not those of the combination experiment
  only_combo <- .keep_experiments(mae, combo)
  expect_identical(names(only_combo), combo)
  again <- .run(only_combo)
  expect_setequal(names(again), c(sa, combo))
  expect_false(setequal(.drugs_in(again[[sa]]), .drugs_in(again[[combo]])))
  for (e in names(again)) {
    se <- again[[e]]
    expect_no_warning(got <- gDRutils::get_drug_units(se))
    expect_setequal(got$drug, .drugs_in(se))
    expect_identical(stats::setNames(got$unit, got$drug), units[got$drug], info = e)
    expect_true(all(got$unit_source == "declared"), info = e)
  }

  # one unit for a drug in the whole object: the raw data can be read back, and the object processed again
  back <- convert_mae_to_raw_data(again)
  stored <- attr(back, "gDR_import", exact = TRUE)$units
  expect_identical(stats::setNames(stored$unit, stored$drug)[drugs], units)
  third <- .run(again)
  expect_setequal(names(third), c(sa, combo))
  for (e in names(third)) {
    expect_identical(.stored_units(third[[e]]), .stored_units(again[[e]]), info = e)
  }

  # the single-agent experiment alone: nothing is made up for the combination experiment
  only_sa <- .run(.keep_experiments(mae, sa))
  expect_identical(names(only_sa), sa)
  expect_identical(.stored_units(only_sa[[sa]]), .stored_units(mae[[sa]]))
})


test_that("reprocessing an MAE gives every experiment the units that any experiment records", {
  sa <- gDRutils::get_supported_experiments("sa")
  combo <- gDRutils::get_supported_experiments("combo")
  raw <- convert_mae_to_raw_data(gDRutils::get_synthetic_data("finalMAE_combo_matrix_small"))
  drugs <- .drugs_in(raw)
  units <- stats::setNames(rep(c("nM", "ng/mL", "uM", "pM", "mg/mL"), length.out = length(drugs)), drugs)
  set_import_units(raw, .units_table(drugs, units, "declared", "drug_table"))
  mae <- .run(raw)

  # a record that lists only some of the drugs of its experiment
  with_record <- function(se, listed) {
    S4Vectors::metadata(se)[["drug_units"]] <- NULL
    if (length(listed)) gDRutils::set_drug_units(se, units[listed], source = "declared") else se
  }
  check <- function(again, info) {
    for (e in names(again)) {
      se <- again[[e]]
      expect_no_warning(got <- gDRutils::get_drug_units(se))
      expect_setequal(got$drug, .drugs_in(se))
      expect_identical(stats::setNames(got$unit, got$drug), units[got$drug], info = paste(info, e))
      expect_true(all(got$unit_source == "declared"), info = paste(info, e))
    }
  }

  # each experiment records other drugs than the other one does
  partial <- mae
  partial[[sa]] <- with_record(mae[[sa]], drugs[1:2])
  partial[[combo]] <- with_record(mae[[combo]], drugs[-(1:2)])
  check(.run(partial), "disjoint records")

  # an experiment without a record has the units of the import that it recorded; the record of the
  # other one adds its drugs
  partial <- mae
  partial[[sa]] <- with_record(mae[[sa]], character(0))
  partial[[combo]] <- with_record(mae[[combo]], drugs[-(1:2)])
  check(.run(partial), "provenance and record")
})


test_that("an MAE whose experiments disagree on the unit of a drug is not reprocessed", {
  sa <- gDRutils::get_supported_experiments("sa")
  combo <- gDRutils::get_supported_experiments("combo")
  raw <- convert_mae_to_raw_data(gDRutils::get_synthetic_data("finalMAE_combo_matrix_small"))
  drugs <- .drugs_in(raw)
  set_import_units(raw, .units_table(drugs, "nM", "declared", "run"))
  mae <- .run(raw)
  mae[[combo]] <- gDRutils::set_drug_units(mae[[combo]], stats::setNames("uM", drugs[1]), source = "declared")
  expect_error(
    suppressMessages(suppressWarnings(runDrugResponseProcessingPipeline(mae))),
    "more than one concentration unit"
  )
})
