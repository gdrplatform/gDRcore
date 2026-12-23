test_that("merge_data works as expected", {

  o_cols <- c("WellRow", "WellColumn", "Barcode")

  manifestFile <- system.file(package = "gDRimport", "extdata", "data1", "manifest.xlsx")
  templateFiles <- list.files(system.file(package = "gDRimport", "extdata", "data1"),
                              pattern = "^Template", full.names = TRUE)
  rawDataFiles <- list.files(system.file(package = "gDRimport", "extdata", "data1"),
                             pattern = "^RawData", full.names = TRUE)

  manifest <- gDRimport::load_manifest(manifestFile)
  template <- gDRimport::load_templates(templateFiles)
  rawData <- gDRimport::load_results(rawDataFiles, manifest$headers, instrument = "EnVision")
  rawData <- data.table::setorderv(data.table::setDF(rawData), o_cols)

  data.table::setDT(manifest$data)
  data.table::setDT(template)
  data.table::setDT(rawData)

  merged_quietly <- purrr::quietly(merge_data)(manifest$data, template, rawData)
  merged <- data.table::setorderv(data.table::setDF(merged_quietly$result), o_cols)

  # checking readout value from rawData
  expect_equal(
    merged$ReadoutValue[merged$WellRow == "A" & merged$WellColumn == 3],
    rawData$ReadoutValue[rawData$WellRow == "A" & rawData$WellColumn == 3]
  )

  # checking templates are loaded
  expect_equal(
    unique(merged$Template),
    unique(manifest$data$Template)
  )

  # checking column names from manifest and rawdata are present
  expect_true(all(names(merged) %in% c(unlist(unname(manifest$headers)), names(rawData))))

  # testing wrong input
  expect_error(
    merge_data("test", template, rawData),
    "Assertion on 'manifest' failed: Must be a data.table",
    fixed = TRUE
  )
})


test_that("merge_data works as expected with duplicated cols", {

  o_cols <- c("WellRow", "WellColumn", "Barcode")

  manifestFile <- system.file(package = "gDRimport", "extdata", "data1", "manifest.xlsx")
  templateFiles <- list.files(system.file(package = "gDRimport", "extdata", "data1"),
                              pattern = "^Template", full.names = TRUE)
  rawDataFiles <- list.files(system.file(package = "gDRimport", "extdata", "data1"),
                             pattern = "^RawData", full.names = TRUE)

  manifest <- gDRimport::load_manifest(manifestFile)
  template <- gDRimport::load_templates(templateFiles)
  rawData <- gDRimport::load_results(rawDataFiles, manifest$headers, instrument = "EnVision")
  rawData <- data.table::setorderv(data.table::setDF(rawData), o_cols)

  data.table::setDT(manifest$data)
  data.table::setDT(template)
  data.table::setDT(rawData)


  template$clid <- "CL00018"

  merged_quietly <- purrr::quietly(merge_data)(manifest$data, template, rawData)
  expect_equal(merged_quietly$warnings[[1]],
               "Merge data: metadata field clid found in both the manifest
        and some templates with inconsistent values;
        values in template supersede the ones in the manifest")
})


test_that("merge_data keeps the import record of the loaded data", {
  data_dir <- system.file(package = "gDRimport", "extdata", "data1")
  l_data <- purrr::quietly(gDRimport::load_data)(
    list.files(data_dir, pattern = "manifest", full.names = TRUE),
    list.files(data_dir, pattern = "^Template", full.names = TRUE),
    list.files(data_dir, pattern = "^RawData", full.names = TRUE)
  )$result
  merged <- purrr::quietly(merge_data)(l_data$manifest, l_data$treatments, l_data$data)$result
  expect_identical(attr(merged, "gDR_import"), gDRimport::get_import_provenance(l_data$data))
  expect_false(is.null(attr(merged, "gDR_import")))
})


test_that("merge_data joins templates whose WellColumn is an integer, as read from a TSV file", {
  data_dir <- system.file(package = "gDRimport", "extdata", "data1")
  l_data <- purrr::quietly(gDRimport::load_data)(
    list.files(data_dir, pattern = "manifest", full.names = TRUE),
    list.files(data_dir, pattern = "^Template", full.names = TRUE),
    list.files(data_dir, pattern = "^RawData", full.names = TRUE)
  )$result
  # templates read from an xlsx file have WellColumn as character, the ones read from a TSV file as integer
  expect_type(l_data$treatments$WellColumn, "character")
  treatments_int <- data.table::copy(l_data$treatments)
  data.table::set(treatments_int, j = "WellColumn", value = as.integer(treatments_int$WellColumn))

  merged_chr <- purrr::quietly(merge_data)(l_data$manifest, l_data$treatments, l_data$data)$result
  merged_int <- purrr::quietly(merge_data)(l_data$manifest, treatments_int, l_data$data)$result

  expect_gt(NROW(merged_int), 0L)
  expect_type(merged_int$WellColumn, "character")
  expect_equal(merged_int, merged_chr)
  # the table of the caller is not changed
  expect_type(treatments_int$WellColumn, "integer")
})


test_that("merge_data merges the TSV test data of gDRimport", {
  skip_if_not_installed("gDRimport")
  skip_if_not("get_test_tsv_data" %in% getNamespaceExports("gDRimport"))

  td <- gDRimport::get_test_tsv_data()
  l_data <- purrr::quietly(gDRimport::load_data)(
    td$m_file, td$t_files, td$r_files, instrument = "long_tsv"
  )$result
  expect_type(l_data$treatments$WellColumn, "integer")

  merged <- purrr::quietly(merge_data)(l_data$manifest, l_data$treatments, l_data$data)$result
  expect_identical(NROW(merged), NROW(l_data$data))
  expect_type(merged$WellColumn, "character")
  expect_false(anyNA(merged[[gDRutils::get_env_identifiers("drug")]]))
  expect_false(anyNA(merged$ReadoutValue))
})

test_that("merge_data annotates every drug of templates that give the name of the first drug only", {
  skip_if_not_installed("gDRimport")

  td <- gDRimport::get_test_data()
  l_data <- purrr::quietly(gDRimport::load_data)(
    gDRimport::manifest_path(td), gDRimport::template_path(td), gDRimport::result_path(td)
  )$result
  treatments <- data.table::copy(l_data$treatments)
  treatments[, DrugName := ifelse(Gnumber == "vehicle", "vehicle", paste("name of", Gnumber))]

  merged <- purrr::quietly(merge_data)(l_data$manifest, treatments, l_data$data)$result
  treated <- merged[Gnumber != "vehicle"]
  expect_identical(treated$DrugName, paste("name of", treated$Gnumber))
  drug_cols <- c("DrugName", "drug_moa", "DrugName_2", "drug_moa_2")
  expect_true(all(drug_cols %in% names(merged)))
  expect_false(anyNA(merged[, drug_cols, with = FALSE]))
})
