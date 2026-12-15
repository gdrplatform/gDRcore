####
# Time-course data through the standard pipeline steps, for the defined windows: Controls with the
# vehicle wells, and the RV and the GR of every window in Normalized and Averaged. The reference
# plate is computed by hand (helper-time_course.R). The fit and the pipeline are in
# test-time_course_fit.R.
####

tc_name <- gDRutils::get_supported_experiments("time-course")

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

test_that("normalize_SE gives the RV and the GR of every window, as the plate has them by construction", {
  se <- normalize_SE(.tc_se(), data_type = tc_name, periods = .tc_periods)
  expect_identical(SummarizedExperiment::assayNames(se),
                   c("RawTreated", "Controls", "LogFoldChange", "Normalized"))
  nz <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Normalized"))

  # the values of a window, not of a frame: no Duration in the assay, the window is the period
  expect_false("Duration" %in% names(nz))
  expect_true(all(c("Concentration", "period", "normalization_type", "x") %in% names(nz)))
  expect_setequal(nz$normalization_type, c("RV", "GR"))
  expect_setequal(nz$period, c("early", "late"))
  # one RV and one GR value of every well in every window: 2 plates x 28 wells
  expect_identical(NROW(nz), 2L * 28L * 2L * 2L)
  expect_identical(nz[, .N, by = c("normalization_type", "period")]$N, rep(56L, 4))
  expect_false(anyNA(nz$x))

  # The windows are [0, 48) with the frames 0, 12, 24 and 36 h, and [48, 96) with 48, 60 and 72 h.
  # DrugA at 0.1 (E = 0.5) has RV(t) of 2^(-t / 48):
  #   in the early window the mean of 1, 2^-0.25, 2^-0.5 and 2^-0.75, (1 + 0.8409 + 0.7071 + 0.5946) / 4, is 0.7857
  #   in the late window the mean of 2^-1, 2^-1.25 and 2^-1.5, (0.5 + 0.4204 + 0.3536) / 3, is 0.4247
  # Its GR is 2^(1 - 0.5) - 1, that is 0.4142, in both windows. The partner DrugB alone at 1 has E = 0.5, the same.
  # The arm (E = 1) has RV(t) of 2^(-t / 24), whose mean is
  #   (1 + 0.7071 + 0.5 + 0.3536) / 4 = 0.6402 early and (0.25 + 0.1768 + 0.125) / 3 = 0.1839 late, and a GR of 0
  # The vehicle is 1 against itself, and grows at the rate of the control: its GR is 2^1 - 1, that is 1.
  value <- function(drug, conc, drug2, conc2, type, window) {
    unique(nz[DrugName == drug & Concentration == conc & DrugName_2 == drug2 &
                Concentration_2 == conc2 & normalization_type == type & period == window, x])
  }
  expect_equal(value("DrugA", 0.1, "vehicle", 0, "RV", "early"), 0.7857)
  expect_equal(value("DrugA", 0.1, "vehicle", 0, "RV", "late"), 0.4247)
  expect_equal(value("DrugA", 0.1, "vehicle", 0, "GR", "early"), 0.4142)
  expect_equal(value("DrugA", 0.1, "vehicle", 0, "GR", "late"), 0.4142)
  expect_equal(value("DrugB", 1, "vehicle", 0, "RV", "early"), 0.7857)
  expect_equal(value("DrugB", 1, "vehicle", 0, "RV", "late"), 0.4247)
  expect_equal(value("DrugB", 1, "vehicle", 0, "GR", "late"), 0.4142)
  expect_equal(value("DrugA", 0.1, "DrugB", 1, "RV", "early"), 0.6402)
  expect_equal(value("DrugA", 0.1, "DrugB", 1, "RV", "late"), 0.1839)
  expect_equal(value("DrugA", 0.1, "DrugB", 1, "GR", "early"), 0)
  expect_equal(value("DrugA", 0.1, "DrugB", 1, "GR", "late"), 0)
  expect_equal(value("vehicle", 0, "vehicle", 0, "RV", "early"), 1)
  expect_equal(value("vehicle", 0, "vehicle", 0, "GR", "late"), 1)

  # every well of every window, the vehicle included, has the analytic value (to the 4 digits kept)
  for (type in c("RV", "GR")) {
    for (p in names(.tc_periods)) {
      w <- nz[normalization_type == type & period == p]
      expect_lte(max(abs(w$x - .tc_analytic(w, .tc_periods[[p]])[[type]])), 1e-4 + 1e-12)
    }
  }
})

test_that("a window holds the frame at its start and not the frame at its end", {
  # DrugA at 0.1, RV(t) = 2^(-t / 48), the half-open windows of the frames 0, 12, 24, 36, 48, ... h
  #   [0, 48):  frames 0, 12, 24, 36 (the frame at time 0, RV 1, belongs to it):  0.7857
  #   [12, 48): frames 12, 24, 36 (a window that starts after time 0): (0.8409 + 0.7071 + 0.5946) / 3 = 0.7142
  #   [24, 48): frames 24 and 36 (the frame at 48 is the start of the next window): (0.7071 + 0.5946) / 2 = 0.6509
  #             and not 24, 36 and 48 together (0.6006)
  periods <- list(from0 = c(0, 48), from12 = c(12, 48), from24 = c(24, 48))
  nz <- .tc_normalized(periods = periods)
  rv <- function(window) {
    unique(nz[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 &
                normalization_type == "RV" & period == window, x])
  }
  expect_equal(rv("from0"), 0.7857)
  expect_equal(rv("from12"), 0.7142)
  expect_equal(rv("from24"), 0.6509)
  # the GR needs two frames; the slope is the same through any two or more frames of the exponential
  gr <- nz[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 & normalization_type == "GR", x]
  expect_equal(gr, rep(0.4142, 12))
})

test_that("the vehicle of the RV is the trimmed mean of the same plate, cell line and frame", {
  input <- .tc_input()
  # four vehicle readings of plate P1 at 24 h: the trimmed mean is 100, the plain mean 125
  input[Barcode == "P1" & Duration == 24 & Gnumber == "vehicle", ReadoutValue := c(80, 100, 100, 220)]
  input[Barcode == "P1" & Duration == 24 & Gnumber == "DrugA" & Concentration == 0.1 & Gnumber_2 == "vehicle",
        ReadoutValue := 50]
  # a window of the frame at 24 h only: the RV of the window is the RV of the frame
  res <- .tc_warnings(.tc_normalized(input, periods = list(f24 = c(24, 25))))
  nz <- res$value

  # DrugA at 0.1 reads 50 on P1: 50 / 100 = 0.5 (50 / 125 would be 0.4); on P2 2^-0.5 = 0.7071
  a <- nz[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 & normalization_type == "RV", x]
  expect_equal(sort(a), c(0.5, 0.5, 0.7071, 0.7071))
  expect_false(0.4 %in% a)
  # the vehicle wells of P1 read 0.8, 1, 1 and 2.2 against 100; the plate P2 is not involved
  veh <- nz[DrugName == "vehicle" & normalization_type == "RV", x]
  expect_equal(sort(veh), sort(c(0.8, 1, 1, 2.2, rep(1, 4))))
  # one frame in the window: no slope, GR is NA, with a warning
  expect_true(all(is.na(nz[normalization_type == "GR", x])))
  expect_match(res$warnings, "fewer than two frames", all = FALSE)
})

test_that("a window with a single frame has the RV of the frame and no GR; a window without frame makes no row", {
  periods <- list(early = c(0, 48), last = c(72, 73), none = c(100, 110))
  res <- .tc_warnings(.tc_normalized(periods = periods))
  nz <- res$value

  expect_setequal(nz$period, c("early", "last"))
  # RV(72 h) of DrugA at 0.1 = 2^-1.5 = 0.3536, of the arm 2^-3 = 0.125
  last <- nz[period == "last"]
  expect_equal(unique(last[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 &
                             normalization_type == "RV", x]), 0.3536)
  expect_equal(unique(last[DrugName_2 == "DrugB" & Concentration == 0.1 & normalization_type == "RV", x]), 0.125)
  expect_true(all(is.na(last[normalization_type == "GR", x])))
  expect_false(anyNA(last[normalization_type == "RV", x]))
  # the window with two or more frames is not touched
  expect_false(anyNA(nz[period == "early", x]))

  # one warning for each, naming the window
  expect_match(res$warnings, "fewer than two frames in the window.*window 'last'", all = FALSE)
  expect_false(any(grepl("window 'early'", res$warnings)))
  expect_match(res$warnings, "no frame in the window(s) 'none' [100, 110)", fixed = TRUE, all = FALSE)

  # no window with a frame at all is an error
  expect_error(suppressWarnings(.tc_normalized(periods = list(none = c(100, 110)))),
               "no window of 'periods' holds a frame")
})

test_that("frames without a value are left out of the mean of a window, with a warning", {
  # No vehicle on plate P2 at 36 h: those wells have no RV at that frame. The window [0, 48) of P2 is the
  # mean of its frames 0, 12 and 24 (the vehicle of P1 is not used for P2); the window [48, 96) is not touched.
  # DrugA at 0.1 on P2, early: (1 + 0.8409 + 0.7071) / 3 = 0.8493
  input <- .tc_input()
  input <- input[!(Barcode == "P2" & Duration == 36 & Gnumber == "vehicle")]
  res <- .tc_warnings(.tc_normalized(input))
  nz <- res$value

  a <- nz[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 & normalization_type == "RV", ]
  expect_equal(sort(a[period == "early", x]), c(0.7857, 0.7857, 0.8493, 0.8493))
  expect_equal(a[period == "late", x], rep(0.4247, 4))
  expect_false(anyNA(nz$x))
  # the GR of the window does not read the vehicle readings at a frame
  expect_equal(nz[normalization_type == "GR" & DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0, x],
               rep(0.4142, 8))

  # the frame without vehicle, and the window that lost it, each with a warning naming the plate and cell line
  expect_match(res$warnings, "plate 'P2', cell line 'CL1', time 36", fixed = TRUE, all = FALSE)
  expect_match(res$warnings, "plate 'P2', cell line 'CL1', window 'early': 1 frame(s) dropped",
               fixed = TRUE, all = FALSE)
  expect_false(any(grepl("window 'late'", res$warnings)))
  expect_false(any(grepl("plate 'P1'", res$warnings)))

  # no vehicle at any frame of a window: NA for the wells of that plate, and the mean over the wells
  # with a value in Averaged
  input2 <- .tc_input()
  input2 <- input2[!(Barcode == "P2" & Duration %in% c(48, 60, 72) & Gnumber == "vehicle")]
  res2 <- .tc_warnings(.tc_normalized(input2))
  late <- res2$value[normalization_type == "RV" & period == "late"]
  # (the vehicle wells of P2 have no frame at all in the window: they make no row)
  expect_identical(sum(is.na(late$x)), 24L)
  expect_false(anyNA(late[!is.na(x), x]))
  expect_match(res2$warnings, "plate 'P2', cell line 'CL1', window 'late': 3 frame(s) dropped",
               fixed = TRUE, all = FALSE)
  se <- average_SE(suppressWarnings(normalize_SE(.tc_se(input2), data_type = tc_name, periods = .tc_periods)),
                   data_type = tc_name)
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Averaged"))
  expect_equal(av[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 &
                    normalization_type == "RV" & period == "late", x], 0.4247)
})

test_that("a cell line without any vehicle has NA for RV and GR and warnings", {
  input <- .tc_input()
  input2 <- .tc_input(cell_lines = "CL2")
  input2 <- input2[Gnumber != "vehicle"]
  res <- .tc_warnings(.tc_normalized(rbind(input, input2)))
  nz <- res$value
  expect_true(all(is.na(nz[CellLineName == "CL2", x])))
  expect_false(anyNA(nz[CellLineName == "CL1", x]))
  expect_equal(nz[CellLineName == "CL1" & normalization_type == "RV" & period == "early" &
                    DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0, x],
               rep(0.7857, 4))
  expect_match(res$warnings, "cell line 'CL2'", all = FALSE)
  expect_match(res$warnings, "GR is NA, there is no control slope", all = FALSE)
})

test_that("without periods the window is all, from the first frame to the last", {
  se <- normalize_SE(.tc_se(), data_type = tc_name)
  # the window is half-open: it ends after the last frame, 72 h
  expect_identical(gDRutils::get_SE_provenance(se)$steps$normalize$settings$periods, list(all = c(0, 73)))
  nz <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Normalized"))
  expect_identical(unique(nz$period), "all")
  expect_identical(NROW(nz), 2L * 28L * 2L)
  # DrugA at 0.1: the mean of the 7 frames, (1 + 0.8409 + 0.7071 + 0.5946 + 0.5 + 0.4204 + 0.3536) / 7 = 0.6309
  v <- function(type, drug2, conc2) {
    unique(nz[DrugName == "DrugA" & Concentration == 0.1 & DrugName_2 == drug2 & Concentration_2 == conc2 &
                normalization_type == type, x])
  }
  expect_equal(v("RV", "vehicle", 0), 0.6309)
  expect_equal(v("GR", "vehicle", 0), 0.4142)
  # the arm: (1 + 0.7071 + 0.5 + 0.3536 + 0.25 + 0.1768 + 0.125) / 7 = 0.4446
  expect_equal(v("RV", "DrugB", 1), 0.4446)
  expect_equal(v("GR", "DrugB", 1), 0)

  # the same through the resolved windows
  se2 <- normalize_SE(.tc_se(), data_type = tc_name, periods = list(all = c(0, 73)))
  expect_identical(gDRutils::get_SE_provenance(se2)$steps$normalize$settings$periods, list(all = c(0, 73)))
  expect_equal(gDRutils::convert_se_assay_to_dt(se2, "Normalized"),
               gDRutils::convert_se_assay_to_dt(se, "Normalized"))
})

test_that("windows with the same end but another name, and overlapping windows, stay apart by their period", {
  periods <- list(early = c(0, 48), mid = c(24, 48), overlap = c(24, 96))
  se <- average_SE(normalize_SE(.tc_se(), data_type = tc_name, periods = periods), data_type = tc_name)
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Averaged"))
  a <- av[DrugName == "DrugA" & Concentration == 0.1 & DrugName_2 == "vehicle"]
  expect_identical(NROW(a), 6L)
  rv <- stats::setNames(a[normalization_type == "RV", x], a[normalization_type == "RV", period])
  # [0, 48): 0.7857; [24, 48): (0.7071 + 0.5946) / 2 = 0.6509;
  # [24, 96): (0.7071 + 0.5946 + 0.5 + 0.4204 + 0.3536) / 5 = 0.5151
  expect_equal(rv[["early"]], 0.7857)
  expect_equal(rv[["mid"]], 0.6509)
  expect_equal(rv[["overlap"]], 0.5151)
  expect_equal(a[normalization_type == "GR", x], rep(0.4142, 3))
})

test_that("normalize_SE checks the windows", {
  se <- .tc_se()
  expect_error(normalize_SE(se, data_type = tc_name, periods = list(c(0, 48))), "periods")
  expect_error(normalize_SE(se, data_type = tc_name, periods = list(a = c(48, 0))),
               "must start before it ends, not 'a' [48, 0)", fixed = TRUE)
  expect_error(normalize_SE(se, data_type = tc_name, periods = list(a = c(0, 48), b = c(5, 5))),
               "must start before it ends, not 'b' [5, 5)", fixed = TRUE)
  expect_error(normalize_SE(se, data_type = tc_name, periods = list(a = c(0, 48, 96))), "periods")
  expect_error(normalize_SE(se, data_type = tc_name, periods = list(a = "x")), "periods")
  expect_error(normalize_SE(se, data_type = tc_name, periods = list(a = c(0, 48), a = c(48, 96))),
               "must be unique, found twice: a")
  expect_error(normalize_SE(se, data_type = tc_name, periods = c(a = 1)), "periods")
  # the pipeline stops before it starts
  expect_error(runDrugResponseProcessingPipeline(.tc_input(), periods = list(a = c(5, 1))), "periods")
})

test_that("periods is ignored for the other data types", {
  sa <- .tc_input(frames = 72)[Gnumber_2 == "vehicle"]
  sa[, c("Gnumber_2", "DrugName_2", "Concentration_2", "drug_moa_2") := NULL]
  sa_name <- gDRutils::get_supported_experiments("sa")
  se <- suppressMessages(create_SE(sa, data_type = sa_name))
  a <- suppressWarnings(normalize_SE(se, data_type = sa_name))
  b <- suppressWarnings(normalize_SE(se, data_type = sa_name, periods = list(early = c(0, 48))))
  expect_identical(SummarizedExperiment::assay(a, "Normalized"), SummarizedExperiment::assay(b, "Normalized"))
  expect_null(gDRutils::get_SE_provenance(b)$steps$normalize$settings$periods)
})

test_that("normalize_SE records the windows, and how RV and GR are made, in the provenance", {
  se <- normalize_SE(.tc_se(), data_type = tc_name, periods = .tc_periods)
  settings <- gDRutils::get_SE_provenance(se)$steps$normalize$settings
  expect_identical(settings$periods, .tc_periods)
  # the frames that each window holds
  expect_identical(settings$timepoints, c(early = "0, 12, 24, 36", late = "48, 60, 72"))
  expect_match(settings$rv, "mean over the frames of the window")
  expect_match(settings$rv, "vehicle")
  expect_match(settings$gr$description, "2^(slope", fixed = TRUE)
  expect_match(settings$gr$description, "control slope")
  expect_null(settings$logfoldchange)
  # the LogFoldChange record stays at the top level, where gDRplots reads it
  expect_identical(settings$n_without_time0, 0L)
  expect_match(settings$method, "log2\\(ReadoutValue\\)")
  expect_true(length(settings$keys) > 0L)
  # the vehicle is matched on the plate and on the duration of its reading
  expect_identical(settings$nested_confounders, c("Barcode", "Duration"))
})

test_that("normalize_SE records the GR of time-course data in the structure of the other types", {
  # gDRplots reads settings$gr as NULL or as a list whose n_pairs names day0, ref_div_time and none
  se <- normalize_SE(.tc_se(), data_type = tc_name, periods = .tc_periods)
  gr <- gDRutils::get_SE_provenance(se)$steps$normalize$settings$gr
  expect_type(gr, "list")
  expect_true(all(c("day0", "ref_div_time", "none") %in% names(gr$n_pairs)))
  expect_true(all(setdiff(names(gr), "description") %in%
                    c("n_pairs", "ref_div_time_cell_lines", "no_gr_cell_lines")))
  # the pairs of the reference plate: the vehicle, DrugA, DrugB and their arm, in one cell line
  expect_identical(gr$n_pairs, c(day0 = 4L, ref_div_time = 0L, none = 0L))
  expect_null(gr$no_gr_cell_lines)
  expect_type(gr$description, "character")

  # a window of one frame gives no GR: the pairs have no method, as in the end-point record
  se_one <- suppressWarnings(normalize_SE(.tc_se(), data_type = tc_name, periods = list(first = c(0, 1))))
  gr_one <- gDRutils::get_SE_provenance(se_one)$steps$normalize$settings$gr
  expect_identical(gr_one$n_pairs, c(day0 = 0L, ref_div_time = 0L, none = 4L))
  expect_identical(gr_one$no_gr_cell_lines, "CL1")
})

test_that(".time_course_gr_methods gives a pair the method day0 when a window has its GR", {
  pairs <- data.table::data.table(
    row_id = c("r1", "r1", "r2", "r2"), col_id = c("c1", "c2", "c1", "c2"),
    gr_early = c(0.4, NA, NA, 0.5), gr_late = c(NA, NA, NA, 0.2)
  )
  norm_dt <- data.table::rbindlist(list(
    pairs[, list(row_id, col_id, period = "early", normalization_type = "RV", x = 1)],
    pairs[, list(row_id, col_id, period = "late", normalization_type = "RV", x = 1)],
    pairs[, list(row_id, col_id, period = "early", normalization_type = "GR", x = gr_early)],
    pairs[, list(row_id, col_id, period = "late", normalization_type = "GR", x = gr_late)]
  ))
  got <- .time_course_gr_methods(norm_dt, c(c1 = "CL1", c2 = "CL2"))
  expect_identical(NROW(got), 4L)
  expect_identical(
    got[order(cell_line, method)],
    data.table::data.table(cell_line = c("CL1", "CL1", "CL2", "CL2"), method = c("day0", "none", "day0", "none"))
  )
})

test_that("time-course normalize_SE does not make a GR value with calculate_GR_value", {
  testthat::local_mocked_bindings(
    calculate_GR_value = function(...) stop("calculate_GR_value is not for time-course data")
  )
  se <- normalize_SE(.tc_se(), data_type = tc_name, periods = .tc_periods)
  nz <- gDRutils::convert_se_assay_to_dt(se, "Normalized")
  expect_true("GR" %in% nz$normalization_type)
})

test_that("the GR of a window is the GR of compute_growth_rates for the same window", {
  # A noisy plate with one well for every treatment, so that the mean over the wells of the stage 1
  # table is the value of the well. The control rate of both is the mean of the slopes of the
  # vehicle wells of the plate, each window against itself. The values are kept to 4 digits.
  set.seed(11)
  input <- .tc_input(reps = 1L)[Barcode == "P1"]
  input[, ReadoutValue := ReadoutValue * exp(stats::rnorm(.N, sd = 0.02))]
  se <- normalize_SE(.tc_se(input), data_type = tc_name, periods = .tc_periods)
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(average_SE(se, data_type = tc_name), "Averaged"))
  ngr <- suppressWarnings(compute_growth_rates(
    se, periods = .tc_periods, normalization_map = c(early = "early", late = "late")
  ))
  key <- c("DrugName", "Concentration", "DrugName_2", "Concentration_2", "period")
  gr <- av[normalization_type == "GR", c(key, "x"), with = FALSE]
  stage1 <- ngr[, c(key, "NormalizedGrowthRate"), with = FALSE]
  both <- merge(gr, stage1, by = key)
  expect_identical(NROW(both), NROW(gr))
  expect_identical(NROW(gr), 2L * (1L + 4L + 4L + 4L))
  # the vehicle has 4 wells, whose mean of 2^(.) - 1 is not 2^(mean) - 1
  treated <- both[DrugName != "vehicle"]
  expect_identical(NROW(treated), 2L * 12L)
  expect_lte(max(abs(treated$x - (2 ^ treated$NormalizedGrowthRate - 1))), 1e-4 + 1e-12)
  # the plate is noisy: the values are not those of an exponential plate
  analytic <- .tc_analytic(data.table::copy(treated)[, CellLineName := "CL1"], c(0, 48))$GR
  expect_gt(max(abs(treated$x - analytic)), 1e-3)
})

test_that("the control slope of the GR is that of the same plate, cell line and window", {
  # P1 grows at 1 doubling per day, P2 at 0.8, in CL1; CL2 grows at 0.5 on the same two plates, in other
  # wells of them (no noise). DrugA at 0.1 takes E = 0.5 doublings per day off the growth of its own plate and
  # cell line:
  #   CL1, P1: 2^(1 - 0.5 / 1) - 1 = 0.4142;  CL1, P2: 2^(1 - 0.5 / 0.8) - 1 = 2^0.375 - 1 = 0.2968
  #   CL2, on both plates: 2^(1 - 0.5 / 0.5) - 1 = 0
  # The mean over the wells of the two plates is 0.3555 for CL1. A control pooled over the plates (mean growth
  # 0.9) would give 0.47 and 0.26, a control pooled over the cell lines of a plate (0.75 on P1) other numbers.
  # The RV does not depend on the growth: 0.7857 in the first window.
  input2 <- .tc_input(growth = c(P1 = 0.5, P2 = 0.5), cell_lines = "CL2")
  # the wells of CL2 are on the plates of CL1, in the rows D to F
  input2[, `:=`(Barcode = sub("_CL2$", "", Barcode), WellRow = LETTERS[match(WellRow, LETTERS) + 3L])]
  input <- rbind(.tc_input(growth = c(P1 = 1, P2 = 0.8)), input2)
  expect_identical(NROW(unique(input[, c("Barcode", "WellRow", "WellColumn")])), 4L * 28L)
  se <- normalize_SE(.tc_se(input), data_type = tc_name, periods = .tc_periods)
  nz <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Normalized"))
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(average_SE(se, data_type = tc_name), "Averaged"))
  a <- function(dt, cl, type) {
    dt[CellLineName == cl & DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 &
         normalization_type == type & period == "early", x]
  }
  expect_equal(sort(a(nz, "CL1", "GR")), c(0.2968, 0.2968, 0.4142, 0.4142))
  expect_equal(a(av, "CL1", "GR"), 0.3555)
  expect_equal(a(nz, "CL2", "GR"), rep(0, 4))
  expect_equal(a(av, "CL1", "RV"), 0.7857)
  expect_equal(a(av, "CL2", "RV"), 0.7857)
  # the vehicle is 1 in RV; in GR it is 1 on every plate and cell line
  expect_equal(unique(nz[DrugName == "vehicle" & normalization_type == "GR", x]), 1)
})

test_that("a plate whose control slope is not positive has NA for GR, with a warning", {
  # the vehicle wells of P2 do not grow: a control slope of 0 is not a valid denominator; the RV, which
  # does not need a slope, is not affected
  res <- .tc_warnings(.tc_normalized(.tc_input(growth = c(P1 = 1, P2 = 0))))
  nz <- res$value
  expect_match(res$warnings, "GR is NA, the control slope is not positive", all = FALSE)
  expect_match(res$warnings, "plate 'P2', cell line 'CL1', window 'early'", fixed = TRUE, all = FALSE)
  expect_match(res$warnings, "plate 'P2', cell line 'CL1', window 'late'", fixed = TRUE, all = FALSE)
  expect_false(any(grepl("plate 'P1'", res$warnings)))
  # 28 wells in 2 windows on the plate P2; P1 has its GR
  expect_identical(sum(is.na(nz[normalization_type == "GR", x])), 56L)
  expect_false(anyNA(nz[normalization_type == "RV", x]))
  expect_equal(nz[normalization_type == "GR" & !is.na(x) & DrugName == "DrugA" & Concentration == 0.1 &
                    Concentration_2 == 0 & period == "early", x], rep(0.4142, 2))
})

test_that("a readout of 0 is left out of the slope of its well, with a warning; the other values do not change", {
  # The well A7 of P1 (DrugA at 0.1) is dead at 60 h: its LogFoldChange there is -Inf. The slope of the
  # window [48, 96) is made from 48 and 72 h, the same on an exponential plate; the RV of 0 is a value.
  input <- .tc_input()
  base <- .tc_normalized(input)
  input[Barcode == "P1" & WellRow == "A" & WellColumn == "7" & Duration == 60, ReadoutValue := 0]
  res <- .tc_warnings(.tc_normalized(input))
  nz <- res$value
  expect_match(res$warnings, "the slope leaves the frame out (1 well(s)): plate 'P1', well 'A7': 1 frame(s)",
               fixed = TRUE, all = FALSE)
  expect_length(res$warnings, 1L)
  # one value changes: the RV of the well in the window [48, 96), (0.5 + 0 + 0.3536) / 3
  ord <- c("rId", "cId", "period", "normalization_type", "x")
  data.table::setorderv(base, ord)
  data.table::setorderv(nz, ord)
  expect_identical(NROW(nz), NROW(base))
  changed <- nz$x != base$x
  expect_identical(sum(changed), 1L)
  expect_identical(nz[changed, paste(DrugName, Concentration, Concentration_2, normalization_type, period)],
                   "DrugA 0.1 0 RV late")
  expect_equal(nz[changed, x], 0.2845)

  # the pipeline goes on to the fit
  fitted <- suppressWarnings(.tc_fitted(input))
  expect_setequal(unique(.tc_metrics_of(fitted)$period), names(.tc_periods))

  # dead at 48 and 60 h: one frame is left in the window [48, 96), so no GR there, as for a window of one frame
  input[Barcode == "P1" & WellRow == "A" & WellColumn == "7" & Duration == 48, ReadoutValue := 0]
  res2 <- .tc_warnings(.tc_normalized(input))
  nz2 <- res2$value
  expect_match(res2$warnings, "plate 'P1', well 'A7': 2 frame(s)", fixed = TRUE, all = FALSE)
  expect_match(res2$warnings, "fewer than two frames in the window.*plate 'P1', cell line 'CL1', window 'late'",
               all = FALSE)
  expect_identical(nz2[is.na(x), paste(DrugName, Concentration, Concentration_2, normalization_type, period)],
                   "DrugA 0.1 0 GR late")
})

test_that("a vehicle of 0 at a frame leaves the RV of the frame out, as a missing vehicle, and the GR as it is", {
  # every vehicle well of P1 reads 0 at 24 h: the treated wells of P1 have no RV at that frame, and the slopes
  # of the vehicle wells are made from the other frames, the same on an exponential plate
  input <- .tc_input()
  base <- .tc_normalized(input)
  input[Barcode == "P1" & Gnumber == "vehicle" & Duration == 24, ReadoutValue := 0]
  res <- .tc_warnings(.tc_normalized(input))
  nz <- res$value
  expect_false(anyNA(nz$x))
  expect_true(all(is.finite(nz$x)))
  expect_match(res$warnings, "plate 'P1', cell line 'CL1', time 24", fixed = TRUE, all = FALSE)
  expect_match(res$warnings, "plate 'P1', cell line 'CL1', window 'early': 1 frame(s) dropped",
               fixed = TRUE, all = FALSE)
  expect_match(res$warnings, "the slope leaves the frame out (4 well(s))", fixed = TRUE, all = FALSE)
  expect_false(any(grepl("plate 'P2'", res$warnings)))

  # DrugA at 0.1 on P1, early: (1 + 0.8409 + 0.5946) / 3 = 0.8118; on P2 and late as before
  a <- nz[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 & normalization_type == "RV"]
  expect_equal(sort(a[period == "early", x]), c(0.7857, 0.7857, 0.8118, 0.8118))
  expect_equal(a[period == "late", x], rep(0.4247, 4))
  expect_equal(unique(nz[DrugName == "vehicle" & normalization_type == "RV", x]), 1)
  # the GR, and the RV of the window [48, 96), do not change
  ord <- c("rId", "cId", "period", "normalization_type", "x")
  data.table::setorderv(base, ord)
  data.table::setorderv(nz, ord)
  expect_identical(NROW(nz), NROW(base))
  same <- nz$normalization_type == "GR" | nz$period == "late"
  expect_equal(nz[same, x], base[same, x])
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

  # a window of the frame at 48 h only
  nz <- suppressWarnings(.tc_normalized(input, periods = list(f48 = c(48, 49))))
  rv_tc <- nz[normalization_type == "RV" & Concentration_2 == 0 & DrugName != "vehicle",
              c("DrugName", "Concentration", "x"), with = FALSE]

  data.table::setorder(rv_end, DrugName, Concentration, x)
  data.table::setorder(rv_tc, DrugName, Concentration, x)
  expect_identical(NROW(rv_tc), NROW(rv_end))
  expect_equal(rv_tc, rv_end, tolerance = 0)
})

test_that("average_SE averages the RV and the GR of the replicate wells of every window", {
  set.seed(7)
  input <- .tc_input()
  input[, ReadoutValue := ReadoutValue * exp(stats::rnorm(.N, sd = 0.05))]
  se <- normalize_SE(.tc_se(input), data_type = tc_name, periods = .tc_periods)
  nz <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Normalized"))
  se <- average_SE(se, data_type = tc_name)
  av <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Averaged"))
  expect_true(all(c("Concentration", "period", "normalization_type", "x", "x_std") %in% names(av)))
  expect_false("Duration" %in% names(av))
  expect_setequal(av$normalization_type, c("RV", "GR"))
  expect_setequal(av$period, c("early", "late"))

  # the RV by hand: per well the mean of the readout over the trimmed vehicle mean of the plate and frame
  # over the frames of the window, 4 digits, then the mean and the SD over the replicate wells and plates
  veh <- input[Gnumber == "vehicle", list(M = mean(ReadoutValue, trim = 0.25)), by = c("Barcode", "Duration")]
  wells <- merge(input, veh, by = c("Barcode", "Duration"))
  wells[, rv := ReadoutValue / M]
  arm <- c("DrugName", "Concentration", "DrugName_2", "Concentration_2")
  key <- c(arm, "period")
  expected <- data.table::rbindlist(lapply(names(.tc_periods), function(p) {
    w <- .tc_periods[[p]]
    inside <- wells[Duration >= w[1] & Duration < w[2]]
    per_well <- inside[, list(rv = round(mean(rv), 4)), by = c("Barcode", "WellRow", "WellColumn", arm)]
    per_well[, list(x = mean(rv), x_std = gDRutils::calc_sd(rv)), by = arm][, period := p]
  }))
  got <- av[normalization_type == "RV", c(key, "x", "x_std"), with = FALSE]
  expected <- expected[, names(got), with = FALSE]
  data.table::setorderv(expected, key)
  data.table::setorderv(got, key)
  expect_identical(NROW(got), NROW(expected))
  expect_equal(got, expected, tolerance = 1e-12, ignore_attr = TRUE)
  expect_true(all(got$x_std > 0))

  # the Averaged values of the wells that Normalized holds (the same wells, per window and type)
  by_hand <- nz[, list(x = mean(x), x_std = gDRutils::calc_sd(x)),
                by = c(key, "normalization_type")]
  m <- merge(by_hand, av, by = c(key, "normalization_type"), suffixes = c(".nz", ".av"))
  expect_identical(NROW(m), NROW(av))
  expect_equal(m$x.nz, m$x.av, tolerance = 1e-12)
  expect_equal(m$x_std.nz, m$x_std.av, tolerance = 1e-12)
})

test_that("the series identifiers of the processed time-course assays are the nested identifiers and the period", {
  se <- normalize_SE(.tc_se(), data_type = tc_name, periods = .tc_periods)
  # the default nested identifiers are those of the record: the period is not an identifier role
  expect_identical(get_default_nested_identifiers(se, tc_name), c("Concentration", "Duration"))
  expect_identical(.get_default_nested_identifiers()[[tc_name]], c("Concentration", "Duration"))
  expect_identical(get_default_nested_identifiers(se, "single-agent"), "Concentration")
  # the window is added where the series of the processed assays are built
  # (the duration is not a column of the normalized assay: it drops out of the series)
  av <- average_SE(se, data_type = tc_name)
  settings <- gDRutils::get_SE_provenance(av)$steps$average$settings
  expect_identical(settings$series_identifiers, c("Concentration", "Duration", "period"))
  expect_false("Duration" %in% names(gDRutils::convert_se_assay_to_dt(av, "Averaged")))
  # the window is kept also for series identifiers that are given
  av_given <- average_SE(se, data_type = tc_name, series_identifiers = "Concentration")
  expect_identical(
    gDRutils::get_SE_provenance(av_given)$steps$average$settings$series_identifiers,
    c("Concentration", "period")
  )
  # the duration is still the nested time key of the raw data
  for (a in c("RawTreated", "LogFoldChange")) {
    expect_true("Duration" %in% BumpyMatrix::commonColnames(SummarizedExperiment::assay(av, a)))
  }
  expect_true("Duration" %in% names(BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(av, "Controls"))))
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

  upgraded <- normalize_SE(old, data_type = tc_name, periods = .tc_periods)
  expect_setequal(SummarizedExperiment::assayNames(upgraded),
                  c("RawTreated", "Controls", "LogFoldChange", "Normalized"))

  ctl_new <- gDRutils::convert_se_assay_to_dt(se_new, "Controls")
  ctl_up <- gDRutils::convert_se_assay_to_dt(upgraded, "Controls")
  cols <- c("rId", "cId", "control_type", "Barcode", "Duration", "isDay0", "CorrectedReadout")
  data.table::setorderv(ctl_new, cols)
  data.table::setorderv(ctl_up, cols)
  expect_identical(NROW(ctl_up), NROW(ctl_new))
  expect_equal(ctl_up[, cols, with = FALSE], ctl_new[, cols, with = FALSE], ignore_attr = TRUE)

  # the same RV and GR as the object made by the current pipeline, and the LogFoldChange is kept
  nz_up <- gDRutils::convert_se_assay_to_dt(upgraded, "Normalized")
  nz_new <- gDRutils::convert_se_assay_to_dt(
    normalize_SE(se_new, data_type = tc_name, periods = .tc_periods), "Normalized"
  )
  expect_equal(nz_up, nz_new, ignore_attr = TRUE)
  expect_equal(gDRutils::convert_se_assay_to_dt(upgraded, "LogFoldChange"),
               gDRutils::convert_se_assay_to_dt(lfc, "LogFoldChange"), ignore_attr = TRUE)

  # an object that has its vehicle wells is not rebuilt
  again <- normalize_SE(upgraded, data_type = tc_name, periods = .tc_periods)
  expect_identical(
    gDRutils::convert_se_assay_to_dt(again, "Controls"),
    gDRutils::convert_se_assay_to_dt(upgraded, "Controls")
  )
})

test_that("a row that has no frame in the windows, or time 0 only, leaves an empty cell and does not stop the steps", {
  # DrugC is read on both plates at time 0 only: its readings are those of DrugA alone, in other wells
  extra <- .tc_input()[Gnumber == "DrugA" & Gnumber_2 == "vehicle" & Duration == 0]
  extra[, `:=`(Gnumber = "DrugC", DrugName = "DrugC", WellRow = LETTERS[match(WellRow, LETTERS) + 4L])]
  input <- rbind(.tc_input(), extra)

  # a window with the frame at time 0: RV of the frame (1), GR needs two frames
  res <- .tc_warnings(.tc_normalized(input))
  nz <- res$value
  expect_identical(unique(nz[DrugName == "DrugC", period]), "early")
  expect_equal(unique(nz[DrugName == "DrugC" & normalization_type == "RV", x]), 1)
  expect_true(all(is.na(nz[DrugName == "DrugC" & normalization_type == "GR", x])))
  expect_match(res$warnings, "fewer than two frames in the window", all = FALSE)

  # a window without its frames: the cell of DrugC has no value, the assay has the dimensions of the SE
  se <- normalize_SE(.tc_se(input), data_type = tc_name, periods = list(late = c(48, 96)))
  expect_identical(dim(SummarizedExperiment::assay(se, "Normalized")), dim(se))
  nz_late <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Normalized"))
  expect_identical(NROW(nz_late[DrugName == "DrugC"]), 0L)
  expect_identical(NROW(nz_late), 2L * 28L * 2L)
  # and the next steps go on without it
  fit <- .tc_fitted(input, periods = list(late = c(48, 96)))
  expect_identical(NROW(.tc_metrics_of(fit)[DrugName == "DrugC"]), 0L)
  expect_identical(NROW(.tc_metrics_of(fit)), 6L)
})

test_that("the upgrade of an old object matches the vehicle on every nested confounder, not on the plate only", {
  # One plate with two batches, in other wells; the second reads 3 times the first, so that a vehicle
  # pooled over the batches would be wrong for both. DrugA at 0.1 has RV 0.7857 in [0, 48) in both.
  one <- .tc_input()[Barcode == "P1"]
  other <- data.table::copy(one)
  other[, `:=`(WellRow = LETTERS[match(WellRow, LETTERS) + 3L], ReadoutValue = ReadoutValue * 3)]
  one[, Batch := "b1"]
  other[, Batch := "b2"]
  input <- rbind(one, other)
  input[, record_id := .I]
  conf <- c("Barcode", "Batch")
  se <- suppressMessages(create_SE(input, data_type = tc_name, nested_confounders = conf))
  fresh <- normalize_SE(se, data_type = tc_name, nested_confounders = conf, periods = .tc_periods)

  old <- normalize_SE_time_course(se)
  SummarizedExperiment::assay(old, "Controls", withDimnames = FALSE) <- .tc_old_controls(se)
  upgraded <- normalize_SE(old, data_type = tc_name, nested_confounders = conf, periods = .tc_periods)

  ctl <- gDRutils::convert_se_assay_to_dt(upgraded, "Controls")
  expect_true(all(c("Barcode", "Batch", "Duration") %in% names(ctl)))
  expect_setequal(ctl[control_type == "UntrtReadout", Batch], c("b1", "b2"))
  nz_up <- gDRutils::convert_se_assay_to_dt(upgraded, "Normalized")
  nz_new <- gDRutils::convert_se_assay_to_dt(fresh, "Normalized")
  expect_equal(nz_up, nz_new, ignore_attr = TRUE)
  a <- nz_up[DrugName == "DrugA" & Concentration == 0.1 & Concentration_2 == 0 & normalization_type == "RV" &
               period == "early", x]
  expect_equal(a, rep(0.7857, 4))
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
      list(average_SE(normalize_SE(.tc_se(input), data_type = tc_name, periods = .tc_periods),
                      data_type = tc_name)), tc_name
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
