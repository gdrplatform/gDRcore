test_that("get_cell_line_annotation works correctly", {
  data <- data.table::data.table(clid = c("CL1", "CL2", "CL3"))
  # Assuming the annotation file "cell_lines.csv" is available in the package "gDRtestData"
  result <- get_cell_line_annotation(data, fill = "unknown", annotation_package = "gDRtestData")
  expect_true("data.table" %in% class(result))
  expect_equal(NROW(result), 3)
  expect_equal(result$clid, c("CL1", "CL2", "CL3"))
  # Check if the fill value is correctly applied to missing annotations
  expect_equal(result$Tissue[result$clid == "CL3"], "unknown")
})

test_that("get_cell_line_annotation fills the annotation from the identifiers without an annotation package", {
  data <- data.table::data.table(clid = c("CL1", "CL2", 3))
  result <- get_cell_line_annotation(data, annotation_package = NULL)
  expect_true(data.table::is.data.table(result))
  expect_equal(result$clid, c("CL1", "CL2", "3"))
  expect_equal(result$CellLineName, result$clid)
  expect_equal(unique(c(result$Tissue, result$parental_identifier, result$subtype)), "unknown")
  expect_true(is.numeric(result$ReferenceDivisionTime))
  expect_true(all(is.na(result$ReferenceDivisionTime)))
})

test_that("get_cell_line_annotation stops when the annotation package is not installed", {
  data <- data.table::data.table(clid = "CL1")
  expect_error(
    get_cell_line_annotation(data, annotation_package = "notAnInstalledPackage"),
    "notAnInstalledPackage"
  )
  expect_error(
    get_cell_line_annotation(data, fname = "missing.csv", annotation_package = "gDRtestData"),
    "missing.csv"
  )
})

test_that("get_default_annotation_package follows the option, then the optional default annotation package", {
  old <- options(gDRcore.annotation_package = "gDRtestData")
  on.exit(options(old), add = TRUE)
  expect_equal(get_default_annotation_package(), "gDRtestData")

  options(gDRcore.annotation_package = NULL)
  expected <- if (requireNamespace("gDRinternal", quietly = TRUE)) "gDRinternal" else NULL
  expect_identical(get_default_annotation_package(), expected)
})

test_that("annotate_dt_with_cell_line works correctly", {
  data <- data.table::data.table(clid = c("CL1", "CL2", "CL3"))
  cell_line_annotation <- data.table::data.table(
    clid = c("CL1", "CL2"),
    CellLineName = c("Cell Line 1", "Cell Line 2"),
    Tissue = c("Tissue 1", "Tissue 2"),
    ReferenceDivisionTime = c(24, 48),
    parental_identifier = c("Parent 1", "Parent 2"),
    subtype = c("Subtype 1", "Subtype 2")
  )
  result <- annotate_dt_with_cell_line(data, cell_line_annotation, fill = "unknown")
  expect_true(all(c(24, 48) %in% result$ReferenceDivisionTime))
  expect_true("data.table" %in% class(result))
  expect_equal(NCOL(result), NCOL(data) + NCOL(cell_line_annotation) - 1)
  expect_equal(result$CellLineName, c("Cell Line 1", "Cell Line 2", "CL3"))
  expect_equal(result$Tissue, c(cell_line_annotation$Tissue, "unknown"))
  expect_equal(result$parental_identifier, c(cell_line_annotation$parental_identifier, "unknown"))
  expect_equal(result$subtype, c(cell_line_annotation$subtype, "unknown"))
})

test_that("annotate_dt_with_cell_line keeps the measurements of cell lines missing from the annotation", {
  data <- data.table::data.table(
    clid = rep(c("CL1", "CL3", "CL4"), each = 2),
    ReadoutValue = c(0.9, 0.8, 0.7, 0.6, 0.5, 0.4)
  )
  data.table::setattr(data, "gDR_import", list(source = "test"))
  cell_line_annotation <- data.table::data.table(
    clid = "CL1", CellLineName = "Cell Line 1", Tissue = "Tissue 1",
    ReferenceDivisionTime = 24, parental_identifier = "Parent 1", subtype = "Subtype 1"
  )
  result <- annotate_dt_with_cell_line(data.table::copy(data), cell_line_annotation)
  expect_equal(NROW(result), NROW(data))
  expect_equal(sort(result$ReadoutValue), sort(data$ReadoutValue))
  expect_equal(result[clid == "CL4", CellLineName], c("CL4", "CL4"))
  expect_equal(result[clid == "CL3", Tissue], c("unknown", "unknown"))
  expect_equal(result[clid == "CL1", CellLineName], c("Cell Line 1", "Cell Line 1"))
  expect_identical(attr(result, "gDR_import"), list(source = "test"))
})

test_that("annotate_dt_with_drug keeps the import record", {
  data <- data.table::data.table(Gnumber = c("drug1", "drug2"), ReadoutValue = c(0.9, 0.5))
  data.table::setattr(data, "gDR_import", list(source = "test"))
  drug_annotation <- data.table::data.table(Gnumber = "drug1", DrugName = "Drug 1", drug_moa = "MoA 1")
  result <- annotate_dt_with_drug(data.table::copy(data), drug_annotation)
  expect_equal(NROW(result), NROW(data))
  expect_identical(attr(result, "gDR_import"), list(source = "test"))
})

test_that("get_drug_annotation works correctly", {
  data <- data.table::data.table(Gnumber = c("drug1", "drug2", "drug3"))
  # Assuming the annotation file "drugs.csv" is available in the package "gDRtestData"
  result <- get_drug_annotation(data, fill = "unknown", annotation_package = "gDRtestData")
  expect_true("data.table" %in% class(result))
  expect_equal(NROW(result), 3)
  expect_equal(result$Gnumber, c("drug1", "drug2", "drug3"))
  # Check if the fill value is correctly applied to missing annotations
  expect_equal(result$drug_moa[result$Gnumber == "drug3"], "unknown")

  complex_data <- data.table::data.table(Gnumber = c("D1", "D2", "D3"), Gnumber_2 = c("D4", "D5", "D6"))
  result <- get_drug_annotation(complex_data, fill = "unknown", annotation_package = "gDRtestData")
  expect_true("data.table" %in% class(result))
  expect_equal(NROW(result), 6)
})

test_that("get_drug_annotation fills the annotation from the identifiers without an annotation package", {
  data <- data.table::data.table(
    Gnumber = c("D1", "D2", "vehicle"),
    Gnumber_2 = c("D3", "D1", "vehicle")
  )
  result <- get_drug_annotation(data, annotation_package = NULL)
  expect_true(data.table::is.data.table(result))
  expect_setequal(result$Gnumber, c("D1", "D2", "D3"))
  expect_equal(result$DrugName, result$Gnumber)
  expect_equal(unique(result$drug_moa), "unknown")

  expect_error(get_drug_annotation(data, annotation_package = "notAnInstalledPackage"), "notAnInstalledPackage")
})

test_that("annotate_dt_with_drug works correctly", {
  data <- data.table::data.table(Gnumber = c("D1", "D2", "D3"))
  drug_annotation <- data.table::data.table(
    Gnumber = c("D1", "D2"),
    DrugName = c("Drug 1", "Drug 2"),
    drug_moa = c("MOA 1", "MOA 2")
  )
  result <- annotate_dt_with_drug(data, drug_annotation, fill = "unknown")
  expect_true("data.table" %in% class(result))
  expect_equal(NCOL(result), NCOL(data) + NCOL(drug_annotation) - 1)
  expect_equal(result$DrugName, c("Drug 1", "Drug 2", "D3"))

  complex_data <- data.table::data.table(Gnumber = c("D1", "D2", "D3"), Gnumber_2 = c("D4", "D5", "D6"))
  complex_drug_annotation <- data.table::data.table(
    Gnumber = c("D1", "D2", "D4", "D5"),
    DrugName = c("Drug 1", "Drug 2", "Drug 4", "Drug 5"),
    drug_moa = c("MOA 1", "MOA 2", "MOA 4", "MOA 5")
  )
  result <- annotate_dt_with_drug(complex_data, complex_drug_annotation, fill = "unknown")
  expect_true("data.table" %in% class(result))
  expect_equal(result$DrugName, c("Drug 1", "Drug 2", "D3"))
  expect_equal(result$DrugName_2, c("Drug 4", "Drug 5", "D6"))
})

test_that("get_drug_annotation_from_dt works as expected", {
  dt_example <- data.table::data.table(Gnumber = "drug_id",
                                       DrugName = "DrugName",
                                       drug_moa = "drug_moa",
                                       some_col = "value")
  annotation <- get_drug_annotation_from_dt(dt_example)
  testthat::expect_true(data.table::is.data.table(annotation))
  testthat::expect_equal(dim(annotation), c(1, 3))
  dt_example$drug_moa <- NULL
  annotation2 <- get_drug_annotation_from_dt(dt_example)
  expect_equal(annotation2$drug_moa, "unknown")
})

test_that("get_cellline_annotation_from_dt works as expected", {
  dt_example <- data.table::data.table(ReadoutValue = runif(5),
                                       clid = paste0("CL", 1:5),
                                       CellLineName = paste0("RandomName", 1:5),
                                       Tissue = paste0("Tissue", 1:5),
                                       ReferenceDivisionTime = 1:5,
                                       parental_identifier = 1:5,
                                       subtype = "subtype",
                                       some_col = "value")
  annotation <- get_cellline_annotation_from_dt(dt_example)
  testthat::expect_true(data.table::is.data.table(annotation))
  testthat::expect_equal(dim(annotation), c(5, 6))
  dt_example$subtype <- NULL
  annotation2 <- get_cellline_annotation_from_dt(dt_example)
  expect_true(all(annotation2$subtype == "unknown"))
})

test_that("annotate_se_with_drug works correctly", {
  se <- SummarizedExperiment::SummarizedExperiment(
    rowData = data.table::data.table(Gnumber = c("D1", "D2", "D3"))
  )
  drug_annotation <- data.table::data.table(
    Gnumber = c("D1", "D2"),
    DrugName = c("Drug 1", "Drug 2"),
    drug_moa = c("MOA 1", "MOA 2")
  )

  annotated_se <- annotate_se_with_drug(se, drug_annotation, fill = "unknown")
  result <- data.table::as.data.table(SummarizedExperiment::rowData(annotated_se))

  expect_true("data.table" %in% class(result))
  expect_equal(result$DrugName, c("Drug 1", "Drug 2", "D3"))
  expect_equal(result$drug_moa, c(drug_annotation$drug_moa, "unknown"))
})

test_that("annotate_mae_with_drug works correctly", {
  se1 <- SummarizedExperiment::SummarizedExperiment(
    rowData = data.table::data.table(Gnumber = c("D1", "D2", "D3"))
  )
  se2 <- SummarizedExperiment::SummarizedExperiment(
    rowData = data.table::data.table(Gnumber = c("D4", "D5", "D6"))
  )
  mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = list(se1 = se1, se2 = se2))

  drug_annotation <- data.table::data.table(
    Gnumber = c("D1", "D2", "D4", "D5"),
    DrugName = c("Drug 1", "Drug 2", "Drug 4", "Drug 5"),
    drug_moa = c("MOA 1", "MOA 2", "MOA 4", "MOA 5")
  )

  annotated_mae <- annotate_mae_with_drug(mae, drug_annotation, fill = "unknown")

  result1 <- data.table::as.data.table(SummarizedExperiment::rowData(
    MultiAssayExperiment::experiments(annotated_mae)[[1]]))
  result2 <- data.table::as.data.table(SummarizedExperiment::rowData(
    MultiAssayExperiment::experiments(annotated_mae)[[2]]))

  expect_true("data.table" %in% class(result1))
  expect_equal(result1$DrugName, c("Drug 1", "Drug 2", "D3"))
  expect_equal(result1$drug_moa, c(drug_annotation$drug_moa[1:2], "unknown"))
  expect_true("data.table" %in% class(result2))
  expect_equal(result2$DrugName, c("Drug 4", "Drug 5", "D6"))
  expect_equal(result2$drug_moa, c(drug_annotation$drug_moa[3:4], "unknown"))
})

test_that("annotate_se_with_cell_line works correctly", {
  se <- SummarizedExperiment::SummarizedExperiment(
    rowData = S4Vectors::DataFrame(Gnumber = "D1", row.names = "r1"),
    colData = S4Vectors::DataFrame(clid = c("CL1", "CL2", "CL3"), row.names = c("c1", "c2", "c3"))
  )
  cell_line_annotation <- data.table::data.table(
    clid = c("CL1", "CL2"),
    CellLineName = c("Cell Line 1", "Cell Line 2"),
    Tissue = c("Tissue 1", "Tissue 2"),
    ReferenceDivisionTime = c(24, 48),
    parental_identifier = c("Parent 1", "Parent 2"),
    subtype = c("Subtype 1", "Subtype 2")
  )

  annotated_se <- annotate_se_with_cell_line(se, cell_line_annotation, fill = "unknown")
  result <- data.table::as.data.table(SummarizedExperiment::colData(annotated_se))

  # cell lines are the columns of an SE: rowData and the column names stay as they were
  expect_identical(SummarizedExperiment::rowData(annotated_se), SummarizedExperiment::rowData(se))
  expect_identical(colnames(annotated_se), colnames(se))

  expect_true("data.table" %in% class(result))
  expect_equal(result$CellLineName, c("Cell Line 1", "Cell Line 2", "CL3"))
  expect_equal(result$Tissue, c(cell_line_annotation$Tissue, "unknown"))
  expect_equal(result$parental_identifier, c(cell_line_annotation$parental_identifier, "unknown"))
  expect_equal(result$subtype, c(cell_line_annotation$subtype, "unknown"))

  cell_line_annotation$CellLineName <- NULL
  expect_error(annotate_se_with_cell_line(se, cell_line_annotation, fill = "unknown"))
})

test_that("annotate_mae_with_cell_line works correctly", {
  se1 <- SummarizedExperiment::SummarizedExperiment(
    colData = data.table::data.table(clid = c("CL1", "CL2", "CL3"))
  )
  se2 <- SummarizedExperiment::SummarizedExperiment(
    colData = data.table::data.table(clid = c("CL4", "CL5", "CL6"))
  )
  mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = list(se1 = se1, se2 = se2))

  cell_line_annotation <- data.table::data.table(
    clid = c("CL1", "CL2", "CL4", "CL5"),
    CellLineName = c("Cell Line 1", "Cell Line 2", "Cell Line 4", "Cell Line 5"),
    Tissue = c("Tissue 1", "Tissue 2", "Tissue 4", "Tissue 5"),
    ReferenceDivisionTime = c(24, 48, 72, 96),
    parental_identifier = c("Parent 1", "Parent 2", "Parent 4", "Parent 5"),
    subtype = c("Subtype 1", "Subtype 2", "Subtype 4", "Subtype 5")
  )

  annotated_mae <- annotate_mae_with_cell_line(mae, cell_line_annotation, fill = "unknown")

  result1 <- data.table::as.data.table(SummarizedExperiment::colData(
    MultiAssayExperiment::experiments(annotated_mae)[[1]]))
  result2 <- data.table::as.data.table(SummarizedExperiment::colData(
    MultiAssayExperiment::experiments(annotated_mae)[[2]]))

  expect_true("data.table" %in% class(result1))
  expect_equal(result1$CellLineName, c("Cell Line 1", "Cell Line 2", "CL3"))
  expect_equal(result1$Tissue, c(cell_line_annotation$Tissue[1:2], "unknown"))
  expect_equal(result1$parental_identifier, c(cell_line_annotation$parental_identifier[1:2], "unknown"))
  expect_equal(result1$subtype, c(cell_line_annotation$subtype[1:2], "unknown"))
  expect_true("data.table" %in% class(result2))
  expect_equal(result2$CellLineName, c("Cell Line 4", "Cell Line 5", "CL6"))
  expect_equal(result2$Tissue, c(cell_line_annotation$Tissue[3:4], "unknown"))
  expect_equal(result2$parental_identifier, c(cell_line_annotation$parental_identifier[3:4], "unknown"))
  expect_equal(result2$subtype, c(cell_line_annotation$subtype[3:4], "unknown"))
})
