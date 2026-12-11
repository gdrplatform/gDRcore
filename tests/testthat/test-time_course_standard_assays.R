####
# Time-course data through the standard pipeline steps: Controls with the vehicle
# wells, RV of every frame in Normalized and Averaged.
#
# The reference plate is computed by hand. Each well grows exponentially,
#   readout(t) = scale * 1000 * 2^(t / 24 * (1 - E_A - E_B)),  E = c / (c + potency),
# so that its RV against the vehicle of the same plate, cell line and time is
#   RV(t) = 2^(-(E_A + E_B) * t / 24):
#   DrugA at 0.1 (potency 0.1, E = 0.5):  RV(48 h) = 0.5
#   DrugB at 1 (potency 1, E = 0.5), the partner alone:  RV(48 h) = 0.5
#   DrugA at 0.1 with DrugB at 1, the arm:  RV(48 h) = 2^(-2) = 0.25
# Two plates: P2 reads 1.5 times the signal of P1, so that a vehicle pooled over
# the plates would be wrong.
####

.tc_potency <- c(vehicle = Inf, DrugA = 0.1, DrugB = 1)

.tc_layout <- function(barcode, scale = 1) {
  layout <- rbind(
    data.table::data.table(Gnumber = "vehicle", Concentration = 0, Gnumber_2 = "vehicle",
                           Concentration_2 = 0, replicate = 1:4),
    data.table::CJ(Gnumber = c("DrugA", "DrugB"), Concentration = c(0.01, 0.1, 1, 10),
                   Gnumber_2 = "vehicle", Concentration_2 = 0, replicate = 1:2),
    data.table::CJ(Gnumber = "DrugA", Concentration = c(0.01, 0.1, 1, 10),
                   Gnumber_2 = "DrugB", Concentration_2 = 1, replicate = 1:2)
  )
  layout[, `:=`(
    WellRow = LETTERS[(seq_len(.N) - 1) %/% 12 + 1],
    WellColumn = as.character((seq_len(.N) - 1) %% 12 + 1),
    DrugName = Gnumber, DrugName_2 = Gnumber_2,
    drug_moa = "unknown", drug_moa_2 = "unknown",
    clid = "CL1", CellLineName = "CL1", Barcode = barcode, scale = scale
  )]
  layout
}

# raw input of two plates read every 12 h up to 72 h
.tc_input <- function(frames = seq(0, 72, 12)) {
  one <- function(barcode, scale) {
    layout <- .tc_layout(barcode, scale)
    dt <- layout[, list(Duration = frames), by = names(layout)]
    dt[, ReadoutValue := scale * 1000 * 2 ^ (Duration / 24 * (
      1 - .tc_effect(Concentration, Gnumber) - .tc_effect(Concentration_2, Gnumber_2)
    ))]
    dt[, c("replicate", "scale") := NULL]
    dt[]
  }
  data.table::rbindlist(list(one("P1", 1), one("P2", 1.5)))
}

# the effect E of a drug: the concentration over the sum of concentration and potency
.tc_effect <- function(conc, drug) unname(conc / (conc + .tc_potency[drug]))

# the RV the plate has by construction
.tc_analytic_rv <- function(dt) {
  round(2 ^ (-(.tc_effect(dt$Concentration, dt$DrugName) +
                 .tc_effect(dt$Concentration_2, dt$DrugName_2)) * dt$Duration / 24), 4)
}

.tc_se <- function(input = .tc_input()) {
  input <- data.table::copy(input)
  # identify_data_type() adds it in the pipeline
  input[, record_id := .I]
  suppressMessages(create_SE(input, data_type = gDRutils::get_supported_experiments("time-course")))
}

# the Controls an SE made before the vehicle wells were stored has: one placeholder per
# control type in every cell
.tc_old_controls <- function(se) {
  cells <- data.table::CJ(rId = rownames(se), cId = colnames(se), sorted = FALSE)
  ph <- cells[, list(control_type = c("UntrtReadout", "Day0Readout"),
                     CorrectedReadout = NA_real_, isDay0 = FALSE), by = c("rId", "cId")]
  BumpyMatrix::splitAsBumpyMatrix(
    S4Vectors::DataFrame(ph[, c("control_type", "CorrectedReadout", "isDay0"), with = FALSE]),
    row = factor(ph$rId, levels = rownames(se)),
    column = factor(ph$cId, levels = colnames(se))
  )
}

# The layout of an SE made before gDRcore 1.11.10, where the duration was not a nested identifier:
# every duration is a row of the SE, with the duration in rowData, and the nested data of RawTreated
# have no Duration column. It is built from the current layout by moving the duration out of the
# nested data into rowData, one row for each row and duration, so that the rows of time 0 hold only
# readings at time 0. The controls are placeholders, LogFoldChange is made by
# normalize_SE_time_course() as it was, and there is no provenance (it came later).
.tc_pre_1_11_10 <- function(se = .tc_se()) {
  dur <- gDRutils::get_env_identifiers("duration")
  nested <- data.table::as.data.table(
    BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se, "RawTreated"))
  )
  key <- unique(nested[, c("row", dur), with = FALSE])
  key[, rn := paste(row, get(dur), sep = "_")]
  row_data <- SummarizedExperiment::rowData(se)[match(key$row, rownames(se)), , drop = FALSE]
  row_data[[dur]] <- key[[dur]]
  rownames(row_data) <- key$rn
  nested <- key[nested, on = c("row", dur)]
  trt <- BumpyMatrix::splitAsBumpyMatrix(
    S4Vectors::DataFrame(nested[, !c("row", "column", "rn", dur), with = FALSE]),
    row = factor(nested$rn, levels = key$rn),
    column = factor(nested$column, levels = colnames(se))
  )
  md <- S4Vectors::metadata(se)
  md$provenance <- NULL
  old <- SummarizedExperiment::SummarizedExperiment(
    assays = list(RawTreated = trt),
    rowData = row_data,
    colData = SummarizedExperiment::colData(se),
    metadata = md
  )
  SummarizedExperiment::assay(old, "Controls", withDimnames = FALSE) <- .tc_old_controls(old)
  normalize_SE_time_course(old)
}

tc_name <- gDRutils::get_supported_experiments("time-course")

test_that("create_SE stores the vehicle wells of time-course data in Controls", {
  input <- .tc_input()
  se <- .tc_se(input)
  ctl <- gDRutils::convert_se_assay_to_dt(se, "Controls")
  expect_true(all(c("Barcode", "Duration") %in% names(ctl)))

  untrt <- ctl[control_type == "UntrtReadout"]
  # 4 vehicle wells x 7 frames x 2 plates, in every cell of the SE
  expect_identical(NROW(se), 4L)
  expect_identical(untrt[, .N, by = c("rId", "cId")]$N, rep(56L, 4))
  expect_setequal(untrt$Barcode, c("P1", "P2"))
  expect_setequal(untrt$Duration, seq(0, 72, 12))
  expect_false(anyNA(untrt$CorrectedReadout))

  # the readings are those of the vehicle wells
  vehicle <- input[Gnumber == "vehicle"]
  first_cell <- untrt[rId == rId[1]]
  expect_equal(sort(first_cell$CorrectedReadout), sort(vehicle$ReadoutValue))
  expect_equal(first_cell[Barcode == "P2" & Duration == 24, sort(CorrectedReadout)],
               rep(1500 * 2, 4))

  # the time 0 reference stays a placeholder: every well has its own reading at time 0
  day0 <- ctl[control_type == "Day0Readout"]
  expect_identical(NROW(day0), 4L)
  expect_true(all(is.na(day0$CorrectedReadout)))
})

test_that("create_SE gives the controls a duration only for time-course data", {
  tc_ctl <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(.tc_se(), "Controls"))
  expect_true("Duration" %in% names(tc_ctl))

  # an end-point plate: the controls of the cell line, matched on the plate
  sa <- .tc_input(frames = 72)[Gnumber_2 == "vehicle"]
  sa[, c("Gnumber_2", "DrugName_2", "Concentration_2", "drug_moa_2") := NULL]
  se <- suppressMessages(create_SE(sa, data_type = gDRutils::get_supported_experiments("sa")))
  sa_ctl <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se, "Controls"))
  expect_false("Duration" %in% names(sa_ctl))
  expect_true("Barcode" %in% names(sa_ctl))
})

test_that("normalize_SE gives time-course data the RV of every frame", {
  se <- normalize_SE(.tc_se(), data_type = tc_name)
  expect_identical(SummarizedExperiment::assayNames(se),
                   c("RawTreated", "Controls", "LogFoldChange", "Normalized"))

  nz <- gDRutils::convert_se_assay_to_dt(se, "Normalized")
  # RV only, the GR of a window is not made here; one value per well and frame after time 0
  expect_identical(unique(nz$normalization_type), "RV")
  expect_identical(sort(unique(nz$Duration)), seq(12, 72, 12))
  expect_true(all(is.na(nz$period)))
  expect_identical(NROW(nz), 2L * (4L + 8L + 8L + 8L) * 6L)
  expect_true(all(c("Concentration", "Duration", "period", "normalization_type", "x") %in% names(nz)))

  # the analytic value of every well, vehicle wells included
  expect_equal(nz$x, .tc_analytic_rv(nz), tolerance = 0)
  expect_equal(max(abs(nz$x - .tc_analytic_rv(nz))), 0)
  expect_true(all(nz[DrugName == "vehicle", x] == 1))

  # the hand-computed values at 48 h
  at48 <- nz[Duration == 48]
  expect_true(all(at48[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0, x] == 0.5))
  expect_true(all(at48[DrugName == "DrugB" & Concentration == 1 & Concentration_2 == 0, x] == 0.5))
  expect_true(all(at48[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 1, x] == 0.25))
})

test_that("the vehicle of RV is the trimmed mean of the same plate, cell line and time", {
  input <- .tc_input()
  # four vehicle readings of plate P1 at 24 h: the trimmed mean is 100, the plain mean 125
  input[Barcode == "P1" & Duration == 24 & Gnumber == "vehicle", ReadoutValue := c(80, 100, 100, 220)]
  input[Barcode == "P1" & Duration == 24 & Gnumber == "DrugA" & Concentration == 0.1 & Gnumber_2 == "vehicle",
        ReadoutValue := 50]
  se <- normalize_SE(.tc_se(input), data_type = tc_name)
  nz <- gDRutils::convert_se_assay_to_dt(se, "Normalized")

  # DrugA at 0.1 reads 50 on P1 at 24 h: 50 / 100 = 0.5 (50 / 125 would be 0.4)
  p1 <- nz[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 & Duration == 24, x]
  expect_true(0.5 %in% p1)
  expect_false(0.4 %in% p1)
  # the vehicle wells of P1 read 0.8, 1, 1 and 2.2 against 100; the plate P2 is not involved
  veh <- nz[DrugName == "vehicle" & Duration == 24, x]
  expect_true(all(c(0.8, 1, 2.2) %in% veh))
  expect_equal(sort(unique(veh)), c(0.8, 1, 2.2))
})

test_that("a frame without a vehicle reading gets NA and a warning with the plate, cell line and time", {
  input <- .tc_input()
  input <- input[!(Barcode == "P2" & Duration == 36 & Gnumber == "vehicle")]
  se <- .tc_se(input)
  expect_warning(
    se <- normalize_SE(se, data_type = tc_name),
    "plate 'P2', cell line 'CL1', time 36"
  )
  nz <- gDRutils::convert_se_assay_to_dt(se, "Normalized")
  # the 24 wells of P2 read at 36 h have no RV; P1 and the other frames are not touched and
  # the vehicle of P1 is not used for P2
  expect_identical(sum(is.na(nz$x)), 24L)
  expect_true(all(nz[is.na(x), Duration] == 36))
  expect_equal(nz[!is.na(x), x], .tc_analytic_rv(nz[!is.na(x)]), tolerance = 0)
  expect_identical(NROW(nz[Duration == 36 & !is.na(x)]), 28L)

  # one warning for all the missing frames, which names each of them once
  input2 <- input[!(Barcode == "P1" & Duration == 12 & Gnumber == "vehicle")]
  w <- tryCatch(normalize_SE(.tc_se(input2), data_type = tc_name), warning = function(w) conditionMessage(w))
  expect_match(w, "2 plate, cell line and time combination")
  expect_match(w, "plate 'P1', cell line 'CL1', time 12", fixed = TRUE)
  expect_match(w, "plate 'P2', cell line 'CL1', time 36", fixed = TRUE)
})

test_that("a cell line without any vehicle gets NA and a warning", {
  input <- .tc_input()
  input2 <- data.table::copy(input)
  input2[, `:=`(clid = "CL2", CellLineName = "CL2", Barcode = paste0(Barcode, "b"))]
  input2 <- input2[Gnumber != "vehicle"]
  se <- .tc_se(rbind(input, input2))
  expect_warning(
    se <- normalize_SE(se, data_type = tc_name),
    "cell line 'CL2'"
  )
  nz <- gDRutils::convert_se_assay_to_dt(se, "Normalized")
  expect_true(all(is.na(nz[CellLineName == "CL2", x])))
  expect_equal(nz[CellLineName == "CL1", x], .tc_analytic_rv(nz[CellLineName == "CL1"]), tolerance = 0)
})

test_that("time-course normalize_SE does not make a GR value", {
  gr_called <- FALSE
  testthat::local_mocked_bindings(
    calculate_GR_value = function(...) {
      gr_called <<- TRUE
      stop("calculate_GR_value is not for time-course data")
    }
  )
  se <- normalize_SE(.tc_se(), data_type = tc_name)
  expect_false(gr_called)
  nz <- gDRutils::convert_se_assay_to_dt(se, "Normalized")
  expect_false("GR" %in% nz$normalization_type)
  # the provenance of the step names what it made
  settings <- gDRutils::get_SE_provenance(se)$steps$normalize$settings
  expect_null(settings$gr)
  expect_match(settings$rv, "vehicle")
  # the LogFoldChange record stays at the top level, where gDRplots reads it
  expect_identical(settings$n_without_time0, 0L)
  expect_match(settings$method, "log2\\(ReadoutValue\\)")
  expect_true(length(settings$keys) > 0L)
  expect_null(settings$logfoldchange)
  expect_identical(settings$nested_confounders, c("Barcode", "Duration"))
})

test_that("RV of time-course data equals the RV of the end-point normalize_SE on the same wells", {
  input <- .tc_input()
  # the wells of one frame, as an end-point plate (single agents only)
  end_point <- input[Duration == 48 & Gnumber_2 == "vehicle"]
  end_point[, c("Gnumber_2", "DrugName_2", "Concentration_2", "drug_moa_2") := NULL]
  sa_name <- gDRutils::get_supported_experiments("sa")
  se_end <- suppressMessages(create_SE(data.table::copy(end_point), data_type = sa_name))
  se_end <- suppressWarnings(normalize_SE(se_end, data_type = sa_name))
  rv_end <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se_end, "Normalized"))
  rv_end <- rv_end[normalization_type == "RV", c("DrugName", "Concentration", "x"), with = FALSE]

  se_tc <- normalize_SE(.tc_se(input), data_type = tc_name)
  nz <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se_tc, "Normalized"))
  rv_tc <- nz[normalization_type == "RV" & Duration == 48 & Concentration_2 == 0 & DrugName != "vehicle",
              c("DrugName", "Concentration", "x"), with = FALSE]

  data.table::setorder(rv_end, DrugName, Concentration, x)
  data.table::setorder(rv_tc, DrugName, Concentration, x)
  expect_identical(NROW(rv_tc), NROW(rv_end))
  expect_equal(rv_tc, rv_end, tolerance = 0)
})

test_that("average_SE averages the RV of the replicate wells of every frame", {
  set.seed(7)
  input <- .tc_input()
  input[, ReadoutValue := ReadoutValue * exp(stats::rnorm(.N, sd = 0.05))]
  se <- normalize_SE(.tc_se(input), data_type = tc_name)
  se <- average_SE(se, data_type = tc_name)
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Averaged"))
  expect_true(all(c("Concentration", "Duration", "period", "normalization_type", "x", "x_std") %in% names(av)))
  expect_identical(unique(av$normalization_type), "RV")

  # the same by hand: the readout over the trimmed vehicle mean of the plate and frame, per well,
  # then the mean and the SD over the replicate wells and plates
  veh <- input[Gnumber == "vehicle", list(M = mean(ReadoutValue, trim = 0.25)), by = c("Barcode", "Duration")]
  wells <- merge(input[Duration > 0], veh, by = c("Barcode", "Duration"))
  wells[, rv := round(ReadoutValue / M, 4)]
  expected <- wells[, list(x = mean(rv), x_std = gDRutils::calc_sd(rv)),
                    by = c("DrugName", "Concentration", "DrugName_2", "Concentration_2", "Duration")]
  got <- av[, c("DrugName", "Concentration", "DrugName_2", "Concentration_2", "Duration", "x", "x_std"), with = FALSE]
  key <- c("DrugName", "Concentration", "DrugName_2", "Concentration_2", "Duration")
  data.table::setorderv(expected, key)
  data.table::setorderv(got, key)
  expect_identical(NROW(got), NROW(expected))
  expect_equal(got, expected, tolerance = 1e-12, ignore_attr = TRUE)
  expect_true(all(got$x_std > 0))
})

test_that("the default series identifiers of time-course data are the concentration, duration and period", {
  se <- normalize_SE(.tc_se(), data_type = tc_name)
  expect_identical(get_default_nested_identifiers(se, tc_name), c("Concentration", "Duration", "period"))
  expect_identical(.get_default_nested_identifiers()[[tc_name]], c("Concentration", "Duration", "period"))
  expect_identical(get_default_nested_identifiers(se, "single-agent"), "Concentration")
  av <- average_SE(se, data_type = tc_name)
  settings <- gDRutils::get_SE_provenance(av)$steps$average$settings
  expect_identical(settings$series_identifiers, c("Concentration", "Duration", "period"))

  # rows of a window with the same end stay apart by the period
  nz <- gDRutils::convert_se_assay_to_dt(se, "Normalized")
  gr <- data.table::copy(nz[Duration == 48])
  gr[, `:=`(normalization_type = "GR", period = "early", x = 0.2)]
  gr2 <- data.table::copy(gr)[, `:=`(period = "late", x = 0.4)]
  bm <- BumpyMatrix::splitAsBumpyMatrix(
    S4Vectors::DataFrame(
      rbind(nz, gr, gr2)[, c("Concentration", "Duration", "period", "normalization_type", "x")]
    ),
    row = factor(c(nz$rId, gr$rId, gr2$rId), levels = rownames(se)),
    column = factor(c(nz$cId, gr$cId, gr2$cId), levels = colnames(se))
  )
  SummarizedExperiment::assay(se, "Normalized", withDimnames = FALSE) <- bm
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(average_SE(se, data_type = tc_name), "Averaged"))
  w <- av[normalization_type == "GR" & Duration == 48 & Concentration == 0.1 &
            DrugName == "DrugA" & DrugName_2 == "vehicle"]
  expect_setequal(w$period, c("early", "late"))
  expect_equal(w[order(period), x], c(0.2, 0.4))
})

test_that("normalize_SE upgrades a time-course object made before the vehicle wells were stored", {
  se_new <- .tc_se()
  lfc <- normalize_SE_time_course(se_new)

  # an old object: the controls are placeholders, there is a LogFoldChange and nothing else
  old <- lfc
  SummarizedExperiment::assay(old, "Controls", withDimnames = FALSE) <- .tc_old_controls(se_new)
  old_ctl <- gDRutils::convert_se_assay_to_dt(old, "Controls")
  expect_true(all(is.na(old_ctl$CorrectedReadout)))
  expect_false("Duration" %in% names(old_ctl))
  expect_false("Normalized" %in% SummarizedExperiment::assayNames(old))

  upgraded <- normalize_SE(old, data_type = tc_name)
  expect_setequal(SummarizedExperiment::assayNames(upgraded),
                  c("RawTreated", "Controls", "LogFoldChange", "Normalized"))

  ctl_new <- gDRutils::convert_se_assay_to_dt(se_new, "Controls")
  ctl_up <- gDRutils::convert_se_assay_to_dt(upgraded, "Controls")
  cols <- c("rId", "cId", "control_type", "Barcode", "Duration", "isDay0", "CorrectedReadout")
  data.table::setorderv(ctl_new, cols)
  data.table::setorderv(ctl_up, cols)
  expect_identical(NROW(ctl_up), NROW(ctl_new))
  expect_equal(ctl_up[, cols, with = FALSE], ctl_new[, cols, with = FALSE], ignore_attr = TRUE)

  # the same RV as the object made by the current pipeline, and the LogFoldChange is kept
  nz_up <- gDRutils::convert_se_assay_to_dt(upgraded, "Normalized")
  nz_new <- gDRutils::convert_se_assay_to_dt(normalize_SE(se_new, data_type = tc_name), "Normalized")
  expect_equal(nz_up, nz_new, ignore_attr = TRUE)
  expect_equal(gDRutils::convert_se_assay_to_dt(upgraded, "LogFoldChange"),
               gDRutils::convert_se_assay_to_dt(lfc, "LogFoldChange"), ignore_attr = TRUE)

  # an object that has its vehicle wells is not rebuilt
  again <- normalize_SE(upgraded, data_type = tc_name)
  expect_identical(
    gDRutils::convert_se_assay_to_dt(again, "Controls"),
    gDRutils::convert_se_assay_to_dt(upgraded, "Controls")
  )
})

test_that("normalize_SE stops on a time-course object made before gDRcore 1.11.10", {
  old <- .tc_pre_1_11_10()

  # the layout: the duration is a column of rowData and not of the nested data of RawTreated, and the
  # rows of time 0 hold nothing else; LogFoldChange has a Duration column, merged from rowData
  dur <- gDRutils::get_env_identifiers("duration")
  rd_dur <- SummarizedExperiment::rowData(old)[[dur]]
  expect_identical(SummarizedExperiment::assayNames(old), c("RawTreated", "Controls", "LogFoldChange"))
  expect_false(dur %in% BumpyMatrix::commonColnames(SummarizedExperiment::assay(old, "RawTreated")))
  expect_true(dur %in% BumpyMatrix::commonColnames(SummarizedExperiment::assay(old, "LogFoldChange")))
  expect_identical(sort(unique(rd_dur)), seq(0, 72, 12))
  expect_identical(NROW(old), 4L * 7L)
  # four rows, one for each treatment, have no reading after time 0
  expect_identical(sum(rd_dur == 0), 4L)

  cond <- tryCatch(normalize_SE(old, data_type = tc_name), error = function(e) e)
  expect_s3_class(cond, "gDRcore_legacy_time_course_layout")
  # it names what was detected and what to do
  msg <- conditionMessage(cond)
  expect_match(msg, "predates gDRcore 1.11.10", fixed = TRUE)
  expect_match(msg, "duration ('Duration') is a column of rowData (7 distinct value(s) over 28 rows)", fixed = TRUE)
  expect_match(msg, "not a column of the nested 'RawTreated' data", fixed = TRUE)
  expect_match(msg, "Rebuild the object with create_SE() from its raw data", fixed = TRUE)
  expect_identical(cond$duration, "Duration")
  expect_identical(cond$raw_treated_assay, "RawTreated")
  expect_error(normalize_SE(old, data_type = tc_name), class = "gDRcore_legacy_time_course_layout")

  # the same without the LogFoldChange, and at the entry point of the controls
  no_lfc <- old
  SummarizedExperiment::assays(no_lfc)[["LogFoldChange"]] <- NULL
  expect_error(normalize_SE(no_lfc, data_type = tc_name), class = "gDRcore_legacy_time_course_layout")
  expect_error(.rebuild_time_course_controls(old, "Controls", "RawTreated"),
               class = "gDRcore_legacy_time_course_layout")

  # the stop makes nothing: the object is not changed
  expect_identical(SummarizedExperiment::assayNames(old), c("RawTreated", "Controls", "LogFoldChange"))
})

test_that("normalize_SE does not stop on an object of the current layout", {
  se <- .tc_se()
  # the layout: the duration is nested, and not in rowData
  expect_true("Duration" %in% BumpyMatrix::commonColnames(SummarizedExperiment::assay(se, "RawTreated")))
  expect_false("Duration" %in% colnames(SummarizedExperiment::rowData(se)))

  # a fresh object, one that was upgraded and one with placeholder controls (made since 1.11.10, before
  # the vehicle wells were stored) are all processed
  fresh <- normalize_SE(se, data_type = tc_name)
  expect_s4_class(fresh, "SummarizedExperiment")
  expect_true("Normalized" %in% SummarizedExperiment::assayNames(fresh))
  expect_gt(NROW(gDRutils::convert_se_assay_to_dt(fresh, "Normalized")), 0L)
  expect_s4_class(normalize_SE(fresh, data_type = tc_name), "SummarizedExperiment")
  placeholders <- normalize_SE_time_course(se)
  SummarizedExperiment::assay(placeholders, "Controls", withDimnames = FALSE) <- .tc_old_controls(se)
  up <- normalize_SE(placeholders, data_type = tc_name)
  expect_s4_class(up, "SummarizedExperiment")
  expect_equal(gDRutils::convert_se_assay_to_dt(up, "Normalized"),
               gDRutils::convert_se_assay_to_dt(fresh, "Normalized"), ignore_attr = TRUE)
})

test_that("the layout check refuses the duration in rowData only when it is not nested as well", {
  se <- .tc_se()
  expect_identical(.assert_time_course_layout(se, "RawTreated"), se)

  # the duration in both places: the current layout with an annotation, read from the nested data
  both <- se
  SummarizedExperiment::rowData(both)[["Duration"]] <- 24
  expect_true("Duration" %in% colnames(SummarizedExperiment::rowData(both)))
  expect_identical(.assert_time_course_layout(both, "RawTreated"), both)

  # in rowData only: the old layout; the assay is the one named, the others do not count
  old <- .tc_pre_1_11_10(se)
  expect_error(.assert_time_course_layout(old, "RawTreated"), class = "gDRcore_legacy_time_course_layout")
  expect_identical(.assert_time_course_layout(old, "LogFoldChange"), old)
})

test_that("an upgraded MAE of time-course data converts to its raw data without loss", {
  input <- .tc_input()
  mae <- MultiAssayExperiment::MultiAssayExperiment(
    experiments = stats::setNames(
      list(average_SE(normalize_SE(.tc_se(input), data_type = tc_name), data_type = tc_name)), tc_name
    )
  )
  raw <- convert_mae_to_raw_data(mae)
  # every reading comes back once: the vehicle wells are in RawTreated and in Controls
  expect_identical(NROW(raw), NROW(input))
  expect_equal(sort(raw$ReadoutValue), sort(input$ReadoutValue))
  expect_equal(raw[, .N, by = Duration][order(Duration)]$N, rep(NROW(input) / 7L, 7L))

  # convert_se_to_raw_data() on the SE alone has no de-duplication: each vehicle reading
  # comes back from RawTreated and again from Controls, once for every row of the SE
  se <- mae[[tc_name]]
  raw_se <- convert_se_to_raw_data(se)
  n_vehicle <- NROW(input[Gnumber == "vehicle"])
  expect_identical(NROW(raw_se), NROW(input) + NROW(se) * n_vehicle)
  expect_identical(NROW(raw_se[!duplicated(record_id)]), NROW(input))
})

test_that("aggregate_ref aggregates the controls over two covariates", {
  ref <- data.table::data.table(
    row = "r", column = "c",
    control_type = "UntrtReadout",
    CorrectedReadout = c(80, 100, 100, 220, 10, 20, 30, 40),
    isDay0 = FALSE,
    Barcode = rep(c("P1", "P2"), each = 4),
    Duration = 24
  )
  res <- aggregate_ref(ref, function(x) mean(x, trim = 0.25), fill_missing = FALSE)
  data.table::setorder(res, Barcode)
  expect_identical(names(res), c("Barcode", "Duration", "UntrtReadout"))
  expect_equal(res$UntrtReadout, c(100, 25))
  expect_equal(res$Duration, c(24, 24))

  # one covariate: the same result as always
  res1 <- aggregate_ref(ref[, !"Duration"], function(x) mean(x, trim = 0.25))
  expect_identical(names(res1), c("Barcode", "UntrtReadout"))
  expect_equal(res1[order(Barcode)]$UntrtReadout, c(100, 25))
  # no covariate
  res0 <- aggregate_ref(ref[Barcode == "P1", !c("Barcode", "Duration")], function(x) mean(x, trim = 0.25))
  expect_equal(res0$UntrtReadout, 100)

  # a combination that has no reading is filled by the mean over the others, or left NA
  ref2 <- rbind(ref, data.table::data.table(row = "r", column = "c", control_type = "Day0Readout",
                                            CorrectedReadout = 5, isDay0 = TRUE, Barcode = "P1", Duration = 0))
  filled <- aggregate_ref(ref2, function(x) mean(x, trim = 0.25))
  left <- aggregate_ref(ref2, function(x) mean(x, trim = 0.25), fill_missing = FALSE)
  expect_false(anyNA(filled))
  expect_true(anyNA(left))
})
