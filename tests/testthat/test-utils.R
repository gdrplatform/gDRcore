test_that("grr_matches works as expected", {
  # Combination data.
  mat_elem <- data.table::data.table(DrugName = rep(c("untreated", "drugA", "drugB", "untreated"), 2),
                                     DrugName_2 = rep(c("untreated", "vehicle", "drugA", "drugB"), 2),
                                     clid = rep(c("C1", "C2"), each = 4))
  untreated_tag <- gDRutils::get_env_identifiers("untreated_tag")
  ref_idx <- which(mat_elem$DrugName %in% untreated_tag | mat_elem$DrugName_2 %in% untreated_tag)
  ref <- mat_elem[ref_idx, ]
  treated <- mat_elem[-ref_idx, ]
  valid <- c("DrugName", "DrugName_2")
  clid <- "clid"
  # split data.tables to simple model with clid column and drug column
  trt <- lapply(valid, function(x) treated[, c(clid, x), with = FALSE])
  trt <- do.call(paste, do.call(rbind, lapply(trt, function(x) setNames(x, names(trt[[1]])))))

  ref <- lapply(valid, function(x) ref[, c(clid, x), with = FALSE])
  ref <- do.call(paste, do.call(rbind, lapply(ref, function(x) setNames(x, names(ref[[1]])))))

  matchTrtRef <- grr_matches(trt, ref, list = FALSE, all.y = FALSE)
  expect_equal(dim(matchTrtRef), c(4, 2))
  expect_s3_class(matchTrtRef, "data.table")

  matchTrtRefList <- grr_matches(trt, ref, list = TRUE)
  expect_equal(length(matchTrtRefList), 4)
})

test_that("cleanup_metadata works as expected", {
  df <- data.table::data.table(clid = "CELL_LINE",
                               Gnumber = "DRUG_1",
                               Concentration = 3,
                               Duration = 72)
  cleanup_df <- purrr::quietly(cleanup_metadata)(df)
  expect_equal(dim(cleanup_df$result), c(1, 11))
})

test_that("cleanup_metadata rounds Duration to six digits, not to whole hours", {
  df <- data.table::data.table(clid = "CELL_LINE",
                               Gnumber = "DRUG_1",
                               Concentration = c(3, 3),
                               Duration = c(0.5, 72.12345678))
  cleanup_df <- purrr::quietly(cleanup_metadata)(df)$result
  expect_identical(cleanup_df[[gDRutils::get_env_identifiers("duration")]], c(0.5, 72.123457))
})

test_that("cleanup_metadata keeps the annotation of the input data when the annotation has none", {
  df <- data.table::data.table(
    clid = c("CL1", "CL1", "CL2"),
    CellLineName = c("line one", "line one", ""),
    Gnumber = c("D1", "D1", "D2"),
    DrugName = c("drug one", "drug one", NA),
    drug_moa = c("moa one", "moa one", NA),
    Gnumber_2 = c("vehicle", "D2", "D3"),
    DrugName_2 = c("vehicle", "drug two", NA),
    Concentration = 1,
    Concentration_2 = c(0, 1, 1),
    Duration = 72
  )
  res <- purrr::quietly(cleanup_metadata)(df,
                                          cell_line_annotation = empty_annotation("cell_line"),
                                          drug_annotation = empty_annotation("drug"))$result

  expect_identical(NROW(res), 3L)
  cl <- unique(res[, c("clid", "CellLineName", "Tissue")])
  expect_identical(cl[order(clid)]$CellLineName, c("line one", "CL2"))
  expect_identical(unique(cl$Tissue), "unknown")
  dr <- unique(res[, c("Gnumber", "DrugName", "drug_moa")])
  expect_identical(dr[order(Gnumber)]$DrugName, c("drug one", "drug two"))
  expect_identical(dr[order(Gnumber)]$drug_moa, c("moa one", "unknown"))
  dr2 <- unique(res[, c("Gnumber_2", "DrugName_2")])
  expect_identical(dr2[order(Gnumber_2)]$DrugName_2, c("drug two", "D3", "vehicle"))
})

test_that("cleanup_metadata keeps the names of the input data and takes the rest from the annotation package", {
  df <- data.table::data.table(
    clid = "CL00011",
    CellLineName = "my line",
    Gnumber = "G00002",
    DrugName = "my drug",
    Gnumber_2 = "G00011",
    Concentration = 1,
    Concentration_2 = 1,
    Duration = 72
  )
  # the log line goes to an appender at the INFO threshold, whatever the threshold of the session
  log_lines <- character(0)
  old_appender <- futile.logger::flog.appender()
  old_threshold <- futile.logger::flog.threshold()
  on.exit({
    futile.logger::flog.appender(old_appender)
    futile.logger::flog.threshold(old_threshold)
  }, add = TRUE)
  futile.logger::flog.appender(function(line) log_lines <<- c(log_lines, line))
  futile.logger::flog.threshold(futile.logger::INFO)
  res <- purrr::quietly(cleanup_metadata)(df)

  expect_true(any(grepl("differ from the annotation", log_lines, fixed = TRUE)))
  expect_identical(res$result$CellLineName, "my line")
  expect_identical(res$result$Tissue, "breast")
  expect_identical(res$result$DrugName, "my drug")
  expect_identical(res$result$drug_moa, "moa_A")
  expect_identical(res$result$DrugName_2, "drug_011")
  expect_identical(res$result$drug_moa_2, "moa_B")
})

test_that("cleanup_metadata keeps the first of several input names of an identifier, with a warning", {
  df <- data.table::data.table(
    clid = c("CL1", "CL1"),
    CellLineName = c("first", "second"),
    Gnumber = "D1",
    Concentration = 1,
    Duration = 72
  )
  expect_warning(
    res <- cleanup_metadata(df, cell_line_annotation = empty_annotation("cell_line"),
                            drug_annotation = empty_annotation("drug")),
    "more than one CellLineName for CL1"
  )
  expect_identical(unique(res$CellLineName), "first")
})

test_that("data_model.character works as expected", {
  expect_equal(data_model("co-dilution"), "single-agent")
  expect_equal(data_model("combination"), "combination")

  expect_error(data_model("single-a"))
  expect_error(data_model(""))
  expect_error(data_model(NULL))
})

test_that("validate_data_models_availability works as expected", {
  d_type <- c("co-dilution", "combination")

  expect_equal(validate_data_models_availability(d_types = d_type,
                                                 s_d_models = gDRutils::get_supported_experiments()),
               NULL)
  expect_equal(validate_data_models_availability(d_types = "single-a",
                                                 s_d_models = gDRutils::get_supported_experiments()),
               NULL)
  expect_error(validate_data_models_availability(d_types = d_type,
                                                 s_d_models = "single_agent"),
               "nested_identifiers_l", fixed = TRUE)
  expect_error(validate_data_models_availability(d_types = d_type,
                                                 s_d_models = NULL),
               "nested_identifiers_l", fixed = TRUE)

})
