test_that("paste_warnings works as expected", {
  fun1 <- function(x) {
    warning("warning 1")
    warning("warning 2")
    10
  }
  funOutput <- purrr::quietly(fun1)()
  expect_warning(paste_warnings(funOutput$warnings), regexp = "warning 1\nwarning 2")
})


test_that("main pipeline functions works as expected", {
  p_dir <- file.path(tempdir(), "pcheck")
  suppressWarnings(dir.create(p_dir))
  on.exit(unlink(p_dir, TRUE))

  # Define path for data stored in gDR package
  dataDir <- system.file("extdata", "data1", package = "gDRimport")

  # Extract path for example raw_data
  manifest <- list.files(dataDir, pattern = "manifest", full.names = TRUE)
  template <- list.files(dataDir, pattern = "Template", full.names = TRUE)
  raw_data <- list.files(dataDir, pattern = "^RawData", full.names = TRUE)
  l_data <- purrr::quietly(gDRimport::load_data)(manifest, template, raw_data)
  imported_data <- purrr::quietly(merge_data)(l_data$result$manifest,
                                               l_data$result$treatments,
                                               l_data$result$data)

  input_data <- imported_data$result

  input_data <- input_data[input_data$CellLineName %in% unique(input_data$CellLineName)[1] &
                           input_data$DrugName_2 %in% gDRutils::get_env_identifiers("untreated_tag"), ]

  ### runDrugResponseProcessingPipeline ###
  expect_true(length(list.files(p_dir)) == 0)

  mae_v1 <- purrr::quietly(runDrugResponseProcessingPipeline)(
    input_data,
    data_dir = p_dir
  )
  expect_true(length(list.files(p_dir)) > 0)
  expect_lte(length(mae_v1$warnings), 3)
  expect_true(any(grepl("Switching into 'Barcode' nested confounder.", mae_v1$warnings)))
  expect_true(any(grepl("method L-BFGS-B uses 'factr'.", mae_v1$warnings)))

  mae_v2 <-
    purrr::quietly(runDrugResponseProcessingPipeline)(
      input_data,
      data_dir = p_dir,
      partial_run = TRUE,
      start_from = "fit_SE"
    )
  expect_length(mae_v2$warnings, 2)

  mae_v3 <-
    purrr::quietly(runDrugResponseProcessingPipeline)(
      input_data,
      data_dir = p_dir,
      partial_run = TRUE,
      start_from = "normalize_SE",
      selected_experiments = c("single-agent")
    )
  expect_lte(length(mae_v3$warnings), 3)
  expect_true(any(grepl("Switching into 'Barcode' nested confounder.", mae_v3$warnings)))
  expect_true(any(grepl("method L-BFGS-B uses 'factr'.", mae_v3$warnings)))

  mae_v4 <-
    purrr::quietly(runDrugResponseProcessingPipeline)(
      mae_v1$result
    )
  expect_true(any(grepl("Switching into 'Barcode' nested confounder.", mae_v3$warnings)))
  expect_true(any(grepl("method L-BFGS-B uses 'factr'.", mae_v3$warnings)))

  expect_identical(mae_v1$result, mae_v2$result)
  expect_identical(mae_v2$result, mae_v3$result)

  mae_v3$result <- gDRutils::MAEpply(mae_v3$result, function(x) {
    SummarizedExperiment::assay(x, "Controls") <- NULL
    SummarizedExperiment::assay(x, "RawTreated") <- NULL
    x
  })

  mae_v4$result <- gDRutils::MAEpply(mae_v4$result, function(x) {
    SummarizedExperiment::assay(x, "Controls") <- NULL
    SummarizedExperiment::assay(x, "RawTreated") <- NULL
    x
  })

  expect_identical(mae_v3$result, mae_v4$result)

  testthat::expect_error(
    runDrugResponseProcessingPipeline(input_data, selected_experiments = "single-agent"),
    "^Selected experiments"
  )

  testthat::expect_error(
    runDrugResponseProcessingPipeline(input_data, partial_run = TRUE),
    "^Path for/to the intermediate data"
  )

  ### prepare_input ###
  nc <- intersect(names(input_data), gDRutils::get_env_identifiers("barcode"))
  inl <- prepare_input(input_data, nc, .get_default_nested_identifiers())
  expect_list(inl)
  inl_names <- c("df_", "df_list", "nested_confounders", "nested_identifiers_l", "exps")
  expect_equal(names(inl), inl_names)

  expect_error(prepare_input(input_data, list(), NULL), "nested_confounders")
  expect_error(prepare_input(input_data, NULL, list()), "nested_identifiers")
})

test_that("runDrugResponseProcessingPipeline processes time-course data", {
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

  # the pipeline no longer stops at the LogFoldChange assay: the RV and the GR of the windows are
  # normalized, averaged and fitted
  periods <- list(early = c(0, 48), late = c(48, 96))
  msgs <- testthat::capture_messages(
    mae <- .tc_quiet(runDrugResponseProcessingPipeline(data.table::copy(input_dt),
                                                       nested_confounders = "Barcode", periods = periods))
  )
  expect_false(any(grepl("stops at the LogFoldChange", msgs)))
  expect_equal(names(MultiAssayExperiment::experiments(mae)), tc_name)
  expect_equal(SummarizedExperiment::assayNames(mae[[tc_name]]),
               c("RawTreated", "Controls", "LogFoldChange", "Normalized", "Averaged", "Metrics"))
  av <- gDRutils::convert_se_assay_to_dt(mae[[tc_name]], "Averaged")
  expect_setequal(av$normalization_type, c("RV", "GR"))
  expect_setequal(av$period, c("early", "late"))
  # DrugA at 0.1, E = 0.5: RV(t) is 2^(-t / 48), the mean over the frames 0, 12, 24, 36 h is 0.7857, and
  # the GR is 2^0.5 - 1, that is 0.4142
  expect_equal(av[DrugName == "DrugA" & Concentration == 0.1 & normalization_type == "RV" &
                    period == "early", x], 0.7857)
  expect_equal(av[DrugName == "DrugA" & Concentration == 0.1 & normalization_type == "GR" &
                    period == "early", x], 0.4142)
  expect_setequal(gDRutils::convert_se_assay_to_dt(mae[[tc_name]], "Metrics")$period, c("early", "late"))

  # the same SE as the steps one after another
  .drop_record_id <- function(dt) dt[, setdiff(names(dt), "record_id"), with = FALSE]
  se_ref <- .tc_quiet(fit_SE(
    average_SE(
      normalize_SE(create_SE(data.table::copy(input_dt), data_type = tc_name),
                   data_type = tc_name, periods = periods),
      data_type = tc_name
    ),
    data_type = tc_name
  ))
  for (assay_name in SummarizedExperiment::assayNames(se_ref)) {
    expect_equal(
      .drop_record_id(gDRutils::convert_se_assay_to_dt(mae[[tc_name]], assay_name)),
      gDRutils::convert_se_assay_to_dt(se_ref, assay_name),
      ignore_attr = TRUE
    )
  }

  # a partial run starts from the average step of a time-course object
  p_dir <- file.path(tempdir(), "tc_partial")
  dir.create(p_dir)
  on.exit(unlink(p_dir, TRUE), add = TRUE)
  mae1 <- .tc_quiet(suppressMessages(runDrugResponseProcessingPipeline(
    data.table::copy(input_dt), nested_confounders = "Barcode", data_dir = p_dir, periods = periods
  )))
  mae2 <- .tc_quiet(suppressMessages(runDrugResponseProcessingPipeline(
    data.table::copy(input_dt), nested_confounders = "Barcode", data_dir = p_dir,
    partial_run = TRUE, start_from = "average_SE", periods = periods
  )))
  expect_equal(SummarizedExperiment::assayNames(mae2[[tc_name]]),
               SummarizedExperiment::assayNames(mae1[[tc_name]]))
  expect_equal(gDRutils::convert_se_assay_to_dt(mae2[[tc_name]], "Averaged"),
               gDRutils::convert_se_assay_to_dt(mae1[[tc_name]], "Averaged"),
               ignore_attr = TRUE)
})

test_that("read_intermediate_data returns the SE saved after each step", {
  p_dir <- file.path(tempdir(), "read_step")
  dir.create(p_dir)
  on.exit(unlink(p_dir, TRUE))
  td <- gDRimport::get_test_data()
  l_tbl <- purrr::quietly(gDRimport::load_data)(
    gDRimport::manifest_path(td), gDRimport::template_path(td), gDRimport::result_path(td)
  )$result
  input_data <- purrr::quietly(merge_data)(l_tbl$manifest, l_tbl$treatments, l_tbl$data)$result
  input_data <- input_data[input_data$CellLineName %in% unique(input_data$CellLineName)[1] &
                           input_data$DrugName_2 %in% gDRutils::get_env_identifiers("untreated_tag"), ]
  sa <- gDRutils::get_supported_experiments("sa")
  mae <- purrr::quietly(runDrugResponseProcessingPipeline)(input_data, data_dir = p_dir)$result

  assays <- lapply(get_pipeline_steps(), function(s) {
    SummarizedExperiment::assayNames(read_intermediate_data(p_dir, s, sa))
  })
  expect_identical(assays[[1]], c("RawTreated", "Controls"))
  expect_true("Normalized" %in% assays[[2]])
  expect_true("Averaged" %in% assays[[3]])
  expect_identical(read_intermediate_data(p_dir, "fit_SE", sa), mae[[sa]])

  expect_error(read_intermediate_data(p_dir, "fit", sa), "Must be element of set")
  expect_error(read_intermediate_data(p_dir, "fit_SE", "combination"), "does not exist")
})

test_that("runDrugResponseProcessingPipeline processes co-dilution data as combination", {
  combo_name <- gDRutils::get_supported_experiments("combo")
  set.seed(2)
  cell_lines <- gDRtestData::create_synthetic_cell_lines()
  drugs <- gDRtestData::create_synthetic_drugs()

  mae <- suppressWarnings(generateCodilutionSmall(cell_lines, drugs, save = FALSE))
  expect_equal(names(MultiAssayExperiment::experiments(mae)), combo_name)
  metrics <- gDRutils::convert_se_assay_to_dt(mae[[combo_name]], "Metrics")
  # one fit per drug pair, ratio and cell line along the total concentration
  codil <- metrics[dilution_drug == "codilution"]
  expect_gt(NROW(codil), 0L)
  expect_true(all(codil[["ratio"]] == 1))
  expect_false(all(codil[["fit_type"]] == "DRCTooFewPointsToFit"))
})

#' Run code with an explicit appender and INFO threshold
#'
#' Sets the futile.logger appender and the INFO threshold for `code`, then restores both.
#' @param appender function that takes a log line, as accepted by `futile.logger::flog.appender()`.
#' @param code expression to evaluate while the appender is set.
#' @return the value of `code`.
#' @noRd
with_logger <- function(appender, code) {
  old_appender <- futile.logger::flog.appender()
  old_threshold <- futile.logger::flog.threshold()
  on.exit({
    futile.logger::flog.appender(old_appender)
    futile.logger::flog.threshold(old_threshold)
  }, add = TRUE)
  futile.logger::flog.appender(appender)
  futile.logger::flog.threshold(futile.logger::INFO)
  force(code)
}

#' Run code with log lines printed to the standard output
#'
#' @param code expression to evaluate while the log lines are printed.
#' @return the value of `code`.
#' @noRd
with_console_logger <- function(code) {
  with_logger(function(line) cat(line, sep = ""), code)
}

#' Run code with log lines signalled as messages
#'
#' @param code expression to evaluate while the log lines are signalled.
#' @return the value of `code`.
#' @noRd
with_message_logger <- function(code) {
  with_logger(function(line) message(line, appendLF = FALSE), code)
}

# the appenders that a pipeline run can meet: printing, signalling messages, and the console appender
# of the installed futile.logger
loggers <- list(
  stdout = with_console_logger,
  message = with_message_logger,
  installed = function(code) with_logger(futile.logger::appender.console(), code)
)

test_that("runDrugResponseProcessingPipeline passes on the warnings of create_SE and keeps its INFO log lines out", {
  td <- gDRimport::get_test_data()
  l_tbl <- purrr::quietly(gDRimport::load_data)(gDRimport::manifest_path(td),
                                                gDRimport::template_path(td),
                                                gDRimport::result_path(td))$result
  input <- purrr::quietly(merge_data)(
    data.table::setDT(l_tbl$manifest),
    data.table::setDT(l_tbl$treatments),
    data.table::setDT(l_tbl$data)
  )$result

  # identify_keys(), called by create_SE(), warns about a control that is not a column
  # and logs the partial matches it finds with futile.logger at INFO level
  out <- with_message_logger(purrr::quietly(runDrugResponseProcessingPipeline)(
    input, nested_confounders = NULL, override_untrt_controls = c(NotAColumn = "x")
  ))
  expect_true(any(grepl("override_untrt_controls", out$warnings)))
  expect_false(any(grepl("Found partial match", out$messages)))
})

test_that(".get_log_lines keeps the WARN, ERROR and FATAL lines of a futile.logger output", {
  output <- paste(
    c("INFO [2026-12-13 10:00:00] info line", "WARN [2026-12-13 10:00:01] warn line",
      "printed by the step itself", "ERROR [2026-12-13 10:00:02] error line",
      "DEBUG [2026-12-13 10:00:03] debug line", "FATAL [2026-12-13 10:00:04] fatal line",
      "TRACE [2026-12-13 10:00:05] WARN [not a record start]"),
    collapse = "\n"
  )
  expect_identical(
    .get_log_lines(output),
    c("WARN [2026-12-13 10:00:01] warn line", "ERROR [2026-12-13 10:00:02] error line",
      "FATAL [2026-12-13 10:00:04] fatal line")
  )
  expect_identical(.get_log_lines(output, levels = "INFO"), "INFO [2026-12-13 10:00:00] info line")
  expect_identical(.get_log_lines(""), character(0))

  printed <- with_console_logger(purrr::quietly(futile.logger::flog.warn)("a %s", "warning")$output)
  expect_match(printed, "^WARN \\[[0-9: -]+\\] a warning$")
  expect_identical(.get_log_lines(printed), printed)
})

test_that(".drop_log_messages drops the INFO, DEBUG and TRACE records and keeps the other messages", {
  messages <- c(
    "INFO [2026-12-13 10:00:00] info line\n", "a message of the step\n",
    "WARN [2026-12-13 10:00:01] warn line\n", "DEBUG [2026-12-13 10:00:02] debug line\n",
    "ERROR [2026-12-13 10:00:03] first line\nsecond line\n", "TRACE [2026-12-13 10:00:04] trace line\n",
    "FATAL [2026-12-13 10:00:05] fatal line\n", "INFO without a time\n"
  )
  expect_identical(.drop_log_messages(messages), messages[c(2, 3, 5, 7, 8)])
  expect_identical(.drop_log_messages(messages, levels = "INFO"), messages[c(1, 2, 8)])
  expect_identical(.drop_log_messages(character(0)), character(0))
})

test_that("run_pipeline_step passes on the WARN and ERROR log lines of a step, once each", {
  run_vars <- list(partial_run = FALSE, start_from = NULL, exp = "single-agent", data_dir = NULL)
  step_fun <- function(x) {
    futile.logger::flog.info("an info line")
    futile.logger::flog.warn("a warn line")
    futile.logger::flog.error("an error line")
    cat("something the step printed\n")
    message("a message of the step")
    x
  }
  out <- with_console_logger(purrr::quietly(run_pipeline_step)(
    run_vars, "create_SE", se = list(), step_fun = step_fun, step_args = list(x = 1)
  ))

  expect_identical(out$result$result, 1)
  logged <- grep("(warn|error|info) line$", unlist(strsplit(out$messages, "\n")), value = TRUE)
  expect_match(logged, "^(WARN|ERROR) \\[", all = TRUE)
  expect_identical(sub("^.*\\] ", "", logged), c("a warn line", "an error line"))
  expect_true(any(grepl("a message of the step", out$messages)))
  expect_false(any(grepl("something the step printed", out$messages)))
  expect_length(out$warnings, 0L)

  # a log line that the appender signals as a message already is not passed on a second time
  out <- with_message_logger(purrr::quietly(run_pipeline_step)(
    run_vars, "create_SE", se = list(), step_fun = step_fun, step_args = list(x = 1)
  ))
  expect_identical(sum(grepl("a warn line", out$messages)), 1L)
})

test_that("run_pipeline_step passes on the same lines under every futile.logger appender", {
  run_vars <- list(partial_run = FALSE, start_from = NULL, exp = "single-agent", data_dir = NULL)
  run_step <- function(logger, step_fun) {
    logger(purrr::quietly(run_pipeline_step)(
      run_vars, "create_SE", se = list(), step_fun = step_fun, step_args = list(x = 1)
    ))
  }
  clean_step <- function(x) {
    futile.logger::flog.info("an info line")
    cat("something the step printed\n")
    message("a message of the step")
    x
  }
  noisy_step <- function(x) {
    futile.logger::flog.info("an info line")
    futile.logger::flog.warn("a warn line")
    futile.logger::flog.error("an error line")
    futile.logger::flog.fatal("a fatal line")
    message("a message of the step")
    x
  }
  expected <- c(
    "WARN [time] a warn line\n", "ERROR [time] an error line\n", "FATAL [time] a fatal line\n",
    "a message of the step\n"
  )

  for (name in names(loggers)) {
    clean <- run_step(loggers[[name]], clean_step)
    expect_identical(clean$result$result, 1, info = name)
    expect_identical(clean$messages, "a message of the step\n", info = name)
    expect_identical(clean$output, "", info = name)

    noisy <- run_step(loggers[[name]], noisy_step)
    passed <- sub("\\[[0-9: -]+\\]", "[time]", noisy$messages)
    expect_identical(sort(passed, method = "radix"), sort(expected, method = "radix"), info = name)
    expect_identical(noisy$output, "", info = name)
  }
})

test_that("runDrugResponseProcessingPipeline passes on the log lines about GR values, and a clean run is silent", {
  raw <- convert_mae_to_raw_data(gDRutils::get_synthetic_data("finalMAE_small.qs2"))
  cl_name_col <- gDRutils::get_env_identifiers("cellline_name")
  div_col <- gDRutils::get_env_identifiers("cellline_ref_div_time")
  first_line <- sort(unique(raw[[cl_name_col]]))[1L]
  log_lines <- function(out) {
    grep("^(WARN|ERROR|FATAL|INFO|DEBUG|TRACE) \\[", unlist(strsplit(out$messages, "\n")), value = TRUE)
  }

  # without the reference division time of one cell line (and with no day 0 plate), normalize_SE()
  # cannot calculate the GR values of that cell line and logs a WARN line
  no_gr <- data.table::copy(raw)
  data.table::set(no_gr, i = which(no_gr[[cl_name_col]] == first_line), j = div_col, value = NA_real_)

  for (name in names(loggers)) {
    clean <- loggers[[name]](purrr::quietly(runDrugResponseProcessingPipeline)(raw))
    expect_identical(length(log_lines(clean)), 0L, info = name)

    out <- loggers[[name]](purrr::quietly(runDrugResponseProcessingPipeline)(no_gr))
    expect_identical(length(log_lines(out)), 1L, info = name)
    expect_match(
      log_lines(out),
      sprintf("^WARN \\[.*\\] could not calculate GR values for 1 cell line\\(s\\): '%s'$", first_line),
      info = name
    )
    expect_s4_class(out$result, "MultiAssayExperiment")
  }
})

test_that("runDrugResponseProcessingPipeline reprocesses an MAE with custom identifiers", {
  mae <- gDRutils::get_synthetic_data("finalMAE_small")
  mae_custom <- mae
  for (e in names(mae_custom)) {
    ids <- gDRutils::get_SE_identifiers(mae_custom[[e]])
    ids[c("drug", "cellline", "concentration", "duration")] <- list("compound_id", "cell_id", "dose_uM", "time_h")
    S4Vectors::metadata(mae_custom[[e]])$identifiers <- ids
    mae_custom[[e]] <- suppressWarnings(gDRutils::standardize_se(mae_custom[[e]], use_default = FALSE))
  }
  gDRutils::reset_env_identifiers()
  on.exit(gDRutils::reset_env_identifiers(), add = TRUE)

  reprocessed <- purrr::quietly(runDrugResponseProcessingPipeline)(mae_custom)$result
  reference <- purrr::quietly(runDrugResponseProcessingPipeline)(mae)$result
  # the columns get the default names, and the metrics are the same as for the default MAE
  expect_identical(gDRutils::get_SE_identifiers(reprocessed[[1]], "drug"), "Gnumber")
  expect_equal(gDRutils::convert_se_assay_to_dt(reprocessed[[1]], "Metrics"),
               gDRutils::convert_se_assay_to_dt(reference[[1]], "Metrics"))
})
