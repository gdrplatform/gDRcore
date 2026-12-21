####
# Tests for fit_SE.timecourse, .compute_growth_rates, .growth_dt_to_se
####

# ---------------------------------------------------------------------------
# Helper: build a minimal LogFoldChange SE without going through create_SE
# (create_SE for time-course requires a full gDRimport-style input with ODBC
# identifiers — this helper constructs the assay directly).
# ---------------------------------------------------------------------------
.make_tc_se <- function(drugs = c("DrugA", "DrugB"),
                        concs = c(0, 0.01, 0.1, 1, 10),
                        durs = c(0, 12, 24, 36, 48, 60, 72, 84, 96),
                        cell_lines = "MCF7",
                        wells = "A",
                        noise_sd = 0.05,
                        seed = 1L) {
  set.seed(seed)
  rows <- data.table::CJ(
    DrugName = c("DMSO", drugs),
    Concentration = concs,
    Duration = durs,
    CellLineName = cell_lines,
    Barcode = "PL01",
    WellRow = wells,
    WellColumn = "1"
  )
  # Remove non-zero DMSO concentrations and zero-drug concentrations for
  # treated rows (simplify: DMSO is always Concentration=0)
  rows <- rows[!(DrugName == "DMSO" & Concentration > 0)]
  rows <- rows[!(DrugName != "DMSO" & Concentration == 0)]

  rows[, LogFoldChange := {
    base <- 0.03 * Duration                       # baseline growth
    drug_effect <- if (all(DrugName == "DMSO")) {
      0
    } else {
      -log10(1 + Concentration) * Duration * 0.01
    }
    base + drug_effect + rnorm(.N, 0, noise_sd)
  }, by = DrugName]

  # row_id = DrugName|CellLineName, col_id = Barcode|plate placeholder
  rows[, row_id := paste0(DrugName, "|", CellLineName)]
  rows[, col_id := Barcode]

  assay_cols <- c("DrugName", "Concentration", "Duration",
                  "CellLineName", "Barcode", "WellRow", "WellColumn",
                  "LogFoldChange")
  bm <- BumpyMatrix::splitAsBumpyMatrix(
    rows[, assay_cols, with = FALSE],
    row = rows$row_id,
    col = rows$col_id
  )

  SummarizedExperiment::SummarizedExperiment(
    assays = list(LogFoldChange = bm)
  )
}


# ---------------------------------------------------------------------------
# Helper: combination time-course SE — single agent, two doublet arms
# (same partner drug at two concentrations) and a triplet arm, plus two
# distinct control tags ("vehicle" and "untreated") so that several control
# rows exist per (CellLine, period).
# ---------------------------------------------------------------------------
.make_tc_combo_se <- function(concs = c(0.01, 0.1, 1, 10),
                              durs = c(0, 24, 48, 72),
                              wells = c("A", "B"),
                              noise_sd = 0,
                              seed = 2L) {
  set.seed(seed)
  ctrl_tags <- gDRutils::get_env_identifiers("untreated_tag")
  vehicle <- ctrl_tags[1L]

  arms <- data.table::rbindlist(list(
    data.table::data.table(arm = "sa", DrugName_2 = vehicle, Concentration_2 = 0,
                           DrugName_3 = vehicle, Concentration_3 = 0),
    data.table::data.table(arm = "doublet_lo", DrugName_2 = "DrugB", Concentration_2 = 0.4,
                           DrugName_3 = vehicle, Concentration_3 = 0),
    data.table::data.table(arm = "doublet_hi", DrugName_2 = "DrugB", Concentration_2 = 0.8,
                           DrugName_3 = vehicle, Concentration_3 = 0),
    data.table::data.table(arm = "triplet", DrugName_2 = "DrugB", Concentration_2 = 0.4,
                           DrugName_3 = "DrugC", Concentration_3 = 0.2)
  ))

  grid <- data.table::CJ(arm = arms$arm, Concentration = concs, Duration = durs,
                         WellRow = wells, sorted = FALSE)
  treated <- merge(grid, arms, by = "arm")
  treated[, DrugName := "DrugA"]

  # One control block per control tag — both are vehicle-like rows that must
  # collapse into a single baseline per (CellLine, period).
  controls <- data.table::CJ(DrugName = ctrl_tags, Duration = durs,
                             WellRow = wells, sorted = FALSE)
  controls[, c("arm", "Concentration", "DrugName_2", "Concentration_2",
               "DrugName_3", "Concentration_3") :=
             .("control", 0, vehicle, 0, vehicle, 0)]

  rows <- data.table::rbindlist(list(treated, controls), use.names = TRUE)
  rows[, CellLineName := "MCF7"]
  rows[, Barcode := "PL01"]
  rows[, WellColumn := "1"]

  # Growth slows with the dose of every drug present in the well.
  rows[, LogFoldChange :=
         0.03 * Duration -
         0.01 * Duration * (log10(1 + Concentration) +
                            0.5 * log10(1 + Concentration_2) +
                            0.5 * log10(1 + Concentration_3)) +
         rnorm(.N, 0, noise_sd)]

  rows[, row_id := paste(DrugName, DrugName_2, DrugName_3, CellLineName, sep = "|")]
  rows[, col_id := Barcode]

  assay_cols <- c("DrugName", "Concentration", "DrugName_2", "Concentration_2",
                  "DrugName_3", "Concentration_3", "Duration", "CellLineName",
                  "Barcode", "WellRow", "WellColumn", "LogFoldChange")
  bm <- BumpyMatrix::splitAsBumpyMatrix(
    rows[, assay_cols, with = FALSE],
    row = rows$row_id,
    col = rows$col_id
  )

  SummarizedExperiment::SummarizedExperiment(
    assays = list(LogFoldChange = bm)
  )
}


# ---------------------------------------------------------------------------
# Helper: noiseless SE whose LogFoldChange is quadratic in Duration, so the
# lm() slope depends on exactly which timepoints fall into a window.
# ---------------------------------------------------------------------------
.make_tc_curved_se <- function(durs, curvature = 5e-4) {
  rows <- data.table::CJ(
    DrugName = c("vehicle", "DrugA"),
    Duration = durs,
    CellLineName = "MCF7",
    Barcode = "PL01",
    WellRow = "A",
    WellColumn = "1"
  )
  rows[, Concentration := ifelse(DrugName == "vehicle", 0, 1)]
  rows[, LogFoldChange := curvature * Duration^2]
  rows[, row_id := paste0(DrugName, "|", CellLineName)]
  rows[, col_id := Barcode]

  assay_cols <- c("DrugName", "Concentration", "Duration", "CellLineName",
                  "Barcode", "WellRow", "WellColumn", "LogFoldChange")
  bm <- BumpyMatrix::splitAsBumpyMatrix(
    rows[, assay_cols, with = FALSE],
    row = rows$row_id,
    col = rows$col_id
  )

  SummarizedExperiment::SummarizedExperiment(
    assays = list(LogFoldChange = bm)
  )
}

# Slope (doublings/day) of the quadratic curve over the given timepoints.
.expected_curved_rate <- function(durs, curvature = 5e-4) {
  y <- curvature * durs^2
  unname(stats::coef(stats::lm(y ~ durs))[2L]) * 24
}


se_tc_small <- .make_tc_se()
# ---------------------------------------------------------------------------
# Helper: a control that grows early and then stops growing, so that the late
# window yields a non-positive denominator while the early window is healthy.
# late_slope < 0 declines (rate_0 < 0); late_slope = 0 plateaus (rate_0 == 0).
# ---------------------------------------------------------------------------
.make_tc_declining_ctrl_se <- function(durs = c(0, 12, 24, 36, 48, 60, 72, 84, 96),
                                       late_slope = -0.01) {
  rows <- data.table::CJ(
    DrugName = c("DMSO", "DrugA"),
    Duration = durs,
    CellLineName = "MCF7",
    Barcode = "PL01",
    WellRow = "A",
    WellColumn = "1"
  )
  rows[, Concentration := data.table::fifelse(DrugName == "DMSO", 0, 1)]
  # The control saturates at 48 h; the treated arm keeps growing slowly.
  rows[, LogFoldChange := data.table::fifelse(
    DrugName == "DMSO",
    data.table::fifelse(Duration <= 48, 0.03 * Duration, 1.44 + late_slope * (Duration - 48)),
    0.012 * Duration
  )]
  rows[, row_id := paste0(DrugName, "|", CellLineName)]
  rows[, col_id := Barcode]

  assay_cols <- c("DrugName", "Concentration", "Duration", "CellLineName",
                  "Barcode", "WellRow", "WellColumn", "LogFoldChange")
  SummarizedExperiment::SummarizedExperiment(
    assays = list(LogFoldChange = BumpyMatrix::splitAsBumpyMatrix(
      rows[, assay_cols, with = FALSE], row = rows$row_id, col = rows$col_id
    ))
  )
}


# Periods are half-open [start, end).
# With durs = c(0,12,24,36,48,60,72,84,96):
#   early: [0, 48)  → 0, 12, 24, 36    ≥ 2 pts per group ✓
#   late:  [48, 96) → 48, 60, 72, 84   ≥ 2 pts per group ✓
periods_std <- list(early = c(0, 48), late = c(48, 96))
norm_map_std <- c(early = "None", late = "early")


# ---------------------------------------------------------------------------
# .compute_growth_rates
# ---------------------------------------------------------------------------

test_that(".compute_growth_rates returns expected columns", {
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  expected_cols <- c("CellLineName", "DrugName", "Concentration", "period",
                     "GrowthRate", "sd_GrowthRate",
                     "NormalizedGrowthRate", "normalization_type")
  expect_true(all(expected_cols %in% names(gr)),
              info = paste("Missing:", toString(setdiff(expected_cols, names(gr)))))
})


test_that(".compute_growth_rates returns one row per (Drug, Conc, CellLine, period)", {
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  key_cols <- c("DrugName", "Concentration", "CellLineName", "period")
  expect_equal(NROW(gr), data.table::uniqueN(gr, by = key_cols))
})


test_that(".compute_growth_rates covers all requested periods", {
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  expect_setequal(unique(gr$period), names(periods_std))
})


test_that(".compute_growth_rates: NormalizedGrowthRate is numeric, finite for treated rows", {
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  treated <- gr[Concentration > 0 & DrugName != "DMSO"]
  expect_true(is.numeric(treated$NormalizedGrowthRate))
  expect_true(all(is.finite(treated$NormalizedGrowthRate)))
})


test_that(".compute_growth_rates 'None' keeps raw GrowthRate, not DMSO-normalised", {
  # early = "None" → NormalizedGrowthRate == GrowthRate (no division by DMSO)
  # late  = "early" → NormalizedGrowthRate == GrowthRate / DMSO_rate[early]
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  early_dmso <- gr[period == "early" & DrugName == "DMSO"]
  early_drug <- gr[period == "early" & DrugName == "DrugA" & Concentration == 1]
  # For "None" period: NormalizedGrowthRate must equal GrowthRate exactly
  expect_equal(early_dmso$NormalizedGrowthRate, early_dmso$GrowthRate)
  expect_equal(early_drug$NormalizedGrowthRate, early_drug$GrowthRate)

  # For "early"-referenced late period: NGR = GrowthRate / DMSO_early_rate
  late_drug <- gr[period == "late" & DrugName == "DrugA" & Concentration == 1]
  dmso_early_rate <- gr[period == "early" & DrugName == "DMSO"]$GrowthRate
  expect_equal(late_drug$NormalizedGrowthRate,
               late_drug$GrowthRate / dmso_early_rate,
               tolerance = 1e-10)
})


test_that(".compute_growth_rates leaves an infinite LogFoldChange out of the slope, with a warning", {
  se <- .make_tc_se(noise_sd = 0)
  clean <- gDRcore:::.compute_growth_rates(se, periods_std, norm_map_std, "LogFoldChange")
  with_lfc <- function(se, idx) {
    dt <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se, "LogFoldChange")))
    dt[idx(dt), LogFoldChange := -Inf]
    SummarizedExperiment::assay(se, "LogFoldChange") <- BumpyMatrix::splitAsBumpyMatrix(
      dt[, !c("row", "column")],
      row = factor(dt$row, levels = rownames(se)),
      col = factor(dt$column, levels = colnames(se))
    )
    se
  }
  # a readout of 0 at 24 h: the slope of the window [0, 48) is made from 0, 12 and 36 h, the same on a linear
  # LogFoldChange
  se_dead <- with_lfc(se, function(dt) dt$DrugName == "DrugA" & dt$Concentration == 1 & dt$Duration == 24)
  expect_warning(
    gr <- gDRcore:::.compute_growth_rates(se_dead, periods_std, norm_map_std, "LogFoldChange"),
    "slope leaves the frame out (1 well(s)): plate 'PL01', well 'A1': 1 frame(s)", fixed = TRUE
  )
  expect_equal(gr, clean, tolerance = 1e-10)

  # one frame left in the window: no rate there, as for a window of one frame
  se_dead3 <- with_lfc(se, function(dt) dt$DrugName == "DrugA" & dt$Concentration == 1 & dt$Duration < 36)
  gr3 <- suppressWarnings(gDRcore:::.compute_growth_rates(se_dead3, periods_std, norm_map_std, "LogFoldChange"))
  arm <- gr3$DrugName == "DrugA" & gr3$Concentration == 1
  expect_true(is.na(gr3[arm & gr3$period == "early", GrowthRate]))
  expect_equal(gr3[!(arm & gr3$period == "early")], clean[!(clean$DrugName == "DrugA" & clean$Concentration == 1 &
                                                              clean$period == "early")], tolerance = 1e-10)
})

test_that(".compute_growth_rates returns empty data.table when no rows in window", {
  # Period range that has no data
  empty_periods <- list(impossible = c(1000, 2000))
  empty_map <- c(impossible = "None")
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, empty_periods, empty_map, "LogFoldChange"
  )
  expect_equal(NROW(gr), 0L)
})


test_that(".compute_growth_rates windows are half-open [start, end)", {
  durs <- c(0, 12, 24, 36)
  se_curved <- .make_tc_curved_se(durs)
  gr <- gDRcore:::.compute_growth_rates(
    se_curved,
    list(early = c(0, 24), late = c(24, 48)),
    c(early = "None", late = "None"),
    "LogFoldChange"
  )
  treated <- gr[DrugName == "DrugA"]
  # early takes {0, 12} (24 belongs to the next window), late takes {24, 36}
  expect_equal(treated[period == "early"]$GrowthRate,
               .expected_curved_rate(c(0, 12)), tolerance = 1e-10)
  expect_equal(treated[period == "late"]$GrowthRate,
               .expected_curved_rate(c(24, 36)), tolerance = 1e-10)
  # Contiguous windows partition the timepoints: no timepoint is used twice
  # and none is dropped, so the two slopes differ on a curved profile.
  expect_false(isTRUE(all.equal(treated[period == "early"]$GrowthRate,
                                treated[period == "late"]$GrowthRate)))
})


test_that(".compute_growth_rates aggregates replicate wells", {
  se_rep <- .make_tc_se(wells = c("A", "B"), noise_sd = 0)
  gr <- gDRcore:::.compute_growth_rates(
    se_rep, periods_std, norm_map_std, "LogFoldChange"
  )
  # Two noiseless replicate wells → sd is defined and equal to zero
  expect_true(all(is.finite(gr$sd_GrowthRate)))
  expect_equal(unique(gr$sd_GrowthRate), 0, tolerance = 1e-12)

  # A single well cannot yield a standard deviation
  gr_single <- gDRcore:::.compute_growth_rates(
    .make_tc_se(wells = "A", noise_sd = 0), periods_std, norm_map_std, "LogFoldChange"
  )
  expect_true(all(is.na(gr_single$sd_GrowthRate)))
})


# ---------------------------------------------------------------------------
# .compute_growth_rates — combination layouts
# ---------------------------------------------------------------------------

test_that(".compute_growth_rates keeps single-agent, doublet and triplet arms separate", {
  se_combo <- .make_tc_combo_se()
  gr <- gDRcore:::.compute_growth_rates(
    se_combo, periods_std, norm_map_std, "LogFoldChange"
  )
  key_cols <- c("DrugName", "Concentration", "DrugName_2", "Concentration_2",
                "DrugName_3", "Concentration_3", "CellLineName", "period")
  expect_true(all(key_cols %in% names(gr)))
  expect_equal(NROW(gr), data.table::uniqueN(gr, by = key_cols))

  # DrugA at 1 uM in the early period: SA + two doublet arms + triplet
  arms <- gr[DrugName == "DrugA" & Concentration == 1 & period == "early"]
  expect_equal(NROW(arms), 4L)
  expect_setequal(arms$Concentration_2, c(0, 0.4, 0.8, 0.4))
  # Doublet arms differ only by partner concentration and must not be pooled
  expect_equal(NROW(arms[DrugName_2 == "DrugB" & DrugName_3 == "vehicle"]), 2L)
})


test_that(".compute_growth_rates collapses several control rows into one baseline", {
  # "vehicle" and "untreated" rows both qualify as controls; without
  # aggregation the baseline merge would be many-to-many and duplicate rows.
  se_combo <- .make_tc_combo_se()
  gr <- gDRcore:::.compute_growth_rates(
    se_combo, periods_std, norm_map_std, "LogFoldChange"
  )
  key_cols <- c("DrugName", "Concentration", "DrugName_2", "Concentration_2",
                "DrugName_3", "Concentration_3", "CellLineName", "period")
  late_treated <- gr[period == "late" & DrugName == "DrugA"]
  expect_equal(NROW(late_treated), data.table::uniqueN(late_treated, by = key_cols))
  expect_true(all(is.finite(late_treated$NormalizedGrowthRate)))

  # NGR = GrowthRate / mean(control rates of the reference period)
  ctrl_rate <- mean(gr[period == "early" &
                         DrugName %in% gDRutils::get_env_identifiers("untreated_tag")]$GrowthRate)
  expect_equal(late_treated$NormalizedGrowthRate,
               late_treated$GrowthRate / ctrl_rate,
               tolerance = 1e-10)
})


# ---------------------------------------------------------------------------
# .growth_dt_to_se
# ---------------------------------------------------------------------------

test_that(".growth_dt_to_se returns a SummarizedExperiment with GrowthRates assay", {
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  se_gr <- gDRcore:::.growth_dt_to_se(gr)
  expect_s4_class(se_gr, "SummarizedExperiment")
  expect_true("GrowthRates" %in% SummarizedExperiment::assayNames(se_gr))
})


test_that(".growth_dt_to_se columns = period names", {
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  se_gr <- gDRcore:::.growth_dt_to_se(gr)
  expect_setequal(colnames(se_gr), names(periods_std))
})


test_that(".growth_dt_to_se GrowthRates cells contain NormalizedGrowthRate column", {
  gr <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  se_gr <- gDRcore:::.growth_dt_to_se(gr)
  bm <- SummarizedExperiment::assay(se_gr, "GrowthRates")
  pk <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(bm))
  expect_true("NormalizedGrowthRate" %in% names(pk))
  expect_true("Concentration" %in% names(pk))
})


test_that(".growth_dt_to_se gives every combo arm its own row", {
  se_combo <- .make_tc_combo_se()
  gr <- gDRcore:::.compute_growth_rates(
    se_combo, periods_std, norm_map_std, "LogFoldChange"
  )
  se_gr <- gDRcore:::.growth_dt_to_se(gr)
  # SA + doublet@0.4 + doublet@0.8 + triplet
  expect_equal(NROW(se_gr), 4L)
  expect_true(all(grepl("^DrugA\\|", rownames(se_gr))))
  # Partner concentration is part of the row key and of the cell content
  expect_true(any(grepl("0\\.8", rownames(se_gr))))
  bm <- SummarizedExperiment::assay(se_gr, "GrowthRates")
  pk <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(bm))
  expect_true("Concentration_2" %in% names(pk))
})


# ---------------------------------------------------------------------------
# compute_growth_rates — public stage 1
# ---------------------------------------------------------------------------

test_that("compute_growth_rates returns the growth rate table, controls included", {
  growth_dt <- compute_growth_rates(se_tc_small, periods_std, norm_map_std)
  expect_s3_class(growth_dt, "data.table")
  expect_true(all(c("GrowthRate", "sd_GrowthRate", "rate_0",
                    "NormalizedGrowthRate", "normalization_type", "period")
                  %in% names(growth_dt)))
  # Controls are kept here — they are only dropped when building the stage 2 SE
  expect_true(any(growth_dt$DrugName == "DMSO"))
  expect_setequal(unique(growth_dt$period), names(periods_std))
})


test_that("compute_growth_rates returns rate_0 even when no controls are present", {
  se_no_ctrl <- se_tc_small[!grepl("^DMSO\\|", rownames(se_tc_small)), ]
  expect_warning(
    growth_dt <- compute_growth_rates(se_no_ctrl, periods_std, norm_map_std),
    "no DMSO/vehicle rows found"
  )
  # The column set is part of the contract — callers must not have to guard
  # against a missing rate_0 on the no-control path.
  expect_true(all(c("GrowthRate", "sd_GrowthRate", "rate_0",
                    "NormalizedGrowthRate", "normalization_type", "period")
                  %in% names(growth_dt)))
  expect_true(all(is.na(growth_dt$rate_0)))
  expect_true(all(is.na(growth_dt$NormalizedGrowthRate)))
})


test_that("growth_rates_to_se builds the stage 2 SE and drops controls", {
  growth_dt <- compute_growth_rates(se_tc_small, periods_std, norm_map_std)
  se_gr <- growth_rates_to_se(growth_dt)
  expect_s4_class(se_gr, "SummarizedExperiment")
  expect_equal(SummarizedExperiment::assayNames(se_gr), "GrowthRates")
  expect_setequal(colnames(se_gr), names(periods_std))
  expect_false(any(grepl("^DMSO\\|", rownames(se_gr))))
})


test_that("compute_growth_rates takes the input assay from the time-course profile", {
  # lfc_assay = NULL resolves to get_fit_profile("time-course")$input_assay
  expect_equal(get_fit_profile("time-course")$input_assay, "LogFoldChange")
  from_profile <- compute_growth_rates(se_tc_small, periods_std, norm_map_std)
  explicit <- compute_growth_rates(se_tc_small, periods_std, norm_map_std,
                                   lfc_assay = "LogFoldChange")
  expect_equal(from_profile, explicit)
})


test_that("compute_growth_rates accepts a custom rate_fn", {
  # Rate from the first and last timepoint only, in doublings per day
  endpoint_rate_fn <- function(dt) {
    ord <- order(dt$Duration)
    lfc <- dt$LogFoldChange[ord]
    dur <- dt$Duration[ord]
    24 * (lfc[length(lfc)] - lfc[1L]) / (dur[length(dur)] - dur[1L])
  }
  gr_custom <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange",
    rate_fn = endpoint_rate_fn
  )
  gr_default <- gDRcore:::.compute_growth_rates(
    se_tc_small, periods_std, norm_map_std, "LogFoldChange"
  )
  expect_equal(NROW(gr_custom), NROW(gr_default))
  expect_true(all(is.finite(gr_custom$GrowthRate)))
  # A different estimator must give different rates on noisy data
  expect_false(isTRUE(all.equal(gr_custom$GrowthRate, gr_default$GrowthRate)))

  # On a noiseless linear profile both estimators agree
  se_linear <- .make_tc_se(noise_sd = 0)
  expect_equal(
    gDRcore:::.compute_growth_rates(se_linear, periods_std, norm_map_std,
                                    "LogFoldChange", rate_fn = endpoint_rate_fn)$GrowthRate,
    gDRcore:::.compute_growth_rates(se_linear, periods_std, norm_map_std,
                                    "LogFoldChange")$GrowthRate,
    tolerance = 1e-10
  )
})


test_that("compute_growth_rates rejects a rate_fn that is not one value per well", {
  expect_error(
    compute_growth_rates(se_tc_small, periods_std, norm_map_std,
                         rate_fn = function(dt) c(1, 2)),
    regexp = "single growth rate"
  )
})


test_that("compute_growth_rates output feeds apply_fit with a custom fit function", {
  # The two-step workflow available for single-agent and combination data:
  # stage 1 → apply_fit(data_type = "time-course-metrics", fit_fn = <custom>)
  se_gr <- growth_rates_to_se(
    compute_growth_rates(se_tc_small, periods_std, norm_map_std)
  )
  mean_fn <- function(dt) {
    data.table::data.table(mean_ngr = mean(dt$NormalizedGrowthRate, na.rm = TRUE))
  }
  se_custom <- apply_fit(
    se_gr,
    fit_fn = mean_fn,
    data_type = "time-course-metrics",
    output_assay = "CustomMetrics",
    merge = "replace",
    fit_source = "custom"
  )
  metrics_dt <- data.table::as.data.table(
    BumpyMatrix::unsplitAsDataFrame(
      SummarizedExperiment::assay(se_custom, "CustomMetrics")
    )
  )
  expect_true("mean_ngr" %in% names(metrics_dt))
  expect_true(all(metrics_dt$fit_source == "custom"))
})


# ---------------------------------------------------------------------------
# fit_SE.timecourse — full pipeline
# ---------------------------------------------------------------------------

test_that("fit_SE.timecourse returns a SummarizedExperiment with Metrics assay", {
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std
  ))
  expect_s4_class(se_fit, "SummarizedExperiment")
  expect_true("Metrics" %in% SummarizedExperiment::assayNames(se_fit))
})


test_that("fit_SE.timecourse Metrics contains expected fit columns", {
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std
  ))
  metrics_dt <- data.table::as.data.table(
    BumpyMatrix::unsplitAsDataFrame(
      SummarizedExperiment::assay(se_fit, "Metrics"),
      row.field = "row", column.field = "column"
    )
  )
  expected_fit_cols <- c("ec50", "xc50", "h", "r2", "x_mean",
                         "x_AOC", "N_conc", "fit_type")
  expect_true(all(expected_fit_cols %in% names(metrics_dt)),
              info = paste("Missing:", toString(setdiff(expected_fit_cols, names(metrics_dt)))))
})


test_that("fit_SE.timecourse columns = period names", {
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std
  ))
  expect_setequal(colnames(se_fit), names(periods_std))
})


test_that("fit_SE.timecourse: custom metrics_assay name is honoured", {
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std,
    metrics_assay = "TC_Metrics"
  ))
  expect_true("TC_Metrics" %in% SummarizedExperiment::assayNames(se_fit))
  expect_false("Metrics" %in% SummarizedExperiment::assayNames(se_fit))
})


test_that("fit_SE.timecourse is deterministic", {
  args <- list(se_tc_small, periods = periods_std, normalization_map = norm_map_std)
  first <- suppressWarnings(do.call(fit_SE.timecourse, args))
  second <- suppressWarnings(do.call(fit_SE.timecourse, args))
  as_dt <- function(se) {
    data.table::as.data.table(
      BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se, "Metrics"))
    )
  }
  expect_equal(as_dt(first), as_dt(second))
})


test_that("fit_SE.timecourse fits every combo arm", {
  se_combo <- .make_tc_combo_se()
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_combo,
    periods = periods_std,
    normalization_map = norm_map_std
  ))
  expect_equal(NROW(se_fit), 4L)
  expect_setequal(colnames(se_fit), names(periods_std))
  metrics_dt <- data.table::as.data.table(
    BumpyMatrix::unsplitAsDataFrame(
      SummarizedExperiment::assay(se_fit, "Metrics"),
      row.field = "row", column.field = "column"
    )
  )
  expect_equal(data.table::uniqueN(metrics_dt, by = c("row", "column")), NROW(metrics_dt))
})


test_that("fit_SE.timecourse keeps the intermediate GrowthRates assay", {
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std
  ))
  expect_setequal(SummarizedExperiment::assayNames(se_fit),
                  c("GrowthRates", "Metrics"))
})


test_that("fit_SE.timecourse accepts a custom fit_fn and records fit_source", {
  mean_fn <- function(dt) {
    data.table::data.table(mean_ngr = mean(dt$NormalizedGrowthRate, na.rm = TRUE))
  }
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std,
    fit_fn = mean_fn
  ))
  metrics_dt <- data.table::as.data.table(
    BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se_fit, "Metrics"))
  )
  expect_true("mean_ngr" %in% names(metrics_dt))
  # A user-supplied fit defaults to fit_source = "custom"
  expect_true(all(metrics_dt$fit_source == "custom"))
  expect_false("ec50" %in% names(metrics_dt))
})


test_that("fit_SE.timecourse honours an explicit fit_source", {
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std,
    fit_fn = function(dt) data.table::data.table(x_mean = mean(dt$NormalizedGrowthRate)),
    fit_source = "my_model"
  ))
  metrics_dt <- data.table::as.data.table(
    BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se_fit, "Metrics"))
  )
  expect_true(all(metrics_dt$fit_source == "my_model"))

  # "gDR" is reserved for the default fit
  expect_error(suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std,
    fit_fn = function(dt) data.table::data.table(x_mean = mean(dt$NormalizedGrowthRate)),
    fit_source = "gDR"
  )), "reserved for the fits of the gDR pipeline")
})


test_that("fit_SE.timecourse default fit records fit_source 'gDR'", {
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std
  ))
  metrics_dt <- data.table::as.data.table(
    BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se_fit, "Metrics"))
  )
  expect_true(all(metrics_dt$fit_source == "gDR"))
})


test_that("fit_SE.timecourse forwards rate_fn to stage 1", {
  constant_rate_fn <- function(dt) 1.5
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std,
    rate_fn = constant_rate_fn
  ))
  growth_dt <- data.table::as.data.table(
    BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se_fit, "GrowthRates"))
  )
  # Every rate is 1.5, so every normalised rate is 1.5 ("None") or 1 (ratio)
  expect_setequal(round(growth_dt$NormalizedGrowthRate, 10), c(1.5, 1))
})


test_that("fit_SE.timecourse errors when 'early' period is missing", {
  bad_periods <- list(mid = c(24, 72))
  bad_norm_map <- c(mid = "None")
  expect_error(
    fit_SE.timecourse(se_tc_small, periods = bad_periods,
                      normalization_map = bad_norm_map),
    "'periods' must contain at least an 'early' entry"
  )
})


test_that("fit_SE.timecourse errors on missing LogFoldChange assay", {
  se_no_lfc <- SummarizedExperiment::SummarizedExperiment(
    assays = list(Averaged = SummarizedExperiment::assay(se_tc_small, "LogFoldChange"))
  )
  expect_error(
    fit_SE.timecourse(se_no_lfc, periods = periods_std,
                      normalization_map = norm_map_std),
    regexp = "LogFoldChange|assay"
  )
})


test_that("fit_SE.timecourse three periods produces three-column SE", {
  se_tc3 <- .make_tc_se(durs = c(0, 24, 48, 72, 96, 120, 144))
  periods3 <- list(early = c(0, 48), mid = c(48, 96), late = c(96, 144))
  norm_map3 <- c(early = "None", mid = "early", late = "early")
  se_fit <- fit_SE.timecourse(se_tc3, periods = periods3,
                              normalization_map = norm_map3)
  expect_setequal(colnames(se_fit), c("early", "mid", "late"))
})


# ---------------------------------------------------------------------------
# fit_SE.timecourse — input validation
# ---------------------------------------------------------------------------

test_that("fit_SE.timecourse requires normalization_map to cover every period", {
  # 'late' has no entry — its rows would otherwise vanish from the output
  expect_error(
    fit_SE.timecourse(se_tc_small, periods = periods_std,
                      normalization_map = c(early = "None")),
    regexp = "equal"
  )
})


test_that("fit_SE.timecourse rejects a normalization target that is not a period", {
  expect_error(
    fit_SE.timecourse(se_tc_small, periods = periods_std,
                      normalization_map = c(early = "None", late = "middle")),
    regexp = "subset"
  )
})


test_that("fit_SE.timecourse rejects an unnamed normalization_map", {
  expect_error(
    fit_SE.timecourse(se_tc_small, periods = periods_std,
                      normalization_map = c("None", "early")),
    regexp = "names|named"
  )
})


test_that("fit_SE.timecourse rejects a non-increasing period window", {
  expect_error(
    fit_SE.timecourse(se_tc_small, periods = list(early = c(48, 48)),
                      normalization_map = c(early = "None")),
    regexp = "TRUE"
  )
})


test_that("fit_SE.timecourse rejects a non-increasing range_conc", {
  expect_error(
    fit_SE.timecourse(se_tc_small, periods = periods_std,
                      normalization_map = norm_map_std,
                      range_conc = c(5, 5e-3)),
    regexp = "TRUE"
  )
})


test_that("fit_SE.timecourse errors when no timepoint falls into any window", {
  expect_error(
    fit_SE.timecourse(se_tc_small, periods = list(early = c(1000, 2000)),
                      normalization_map = c(early = "None")),
    regexp = "no growth rates could be computed"
  )
})

# ---------------------------------------------------------------------------
# get_period_timepoints
# ---------------------------------------------------------------------------

test_that("get_period_timepoints lists the timepoints inside each window", {
  se_curved <- .make_tc_curved_se(c(0, 12, 24, 36, 48))
  tp <- get_period_timepoints(se_curved, list(early = c(0, 24), late = c(24, 48)),
                              "LogFoldChange")
  expect_equal(tp$period, c("early", "late"))
  expect_equal(tp$window, c("0 - 24", "24 - 48"))
  expect_equal(tp$n, c(2L, 2L))
  expect_equal(tp$timepoints, c("0, 12", "24, 36"))
})


test_that("get_period_timepoints agrees with the points .compute_growth_rates fits", {
  # The whole point of the listing is that it cannot drift from the rates.
  durs <- c(0, 12, 24, 36)
  se_curved <- .make_tc_curved_se(durs)
  periods <- list(early = c(0, 24), late = c(24, 48))
  tp <- get_period_timepoints(se_curved, periods, "LogFoldChange")
  gr <- gDRcore:::.compute_growth_rates(
    se_curved, periods, c(early = "None", late = "None"), "LogFoldChange"
  )
  treated <- gr[DrugName == "DrugA"]
  for (p in c("early", "late")) {
    listed <- as.numeric(strsplit(tp[period == p]$timepoints, ", ")[[1L]])
    expect_equal(treated[period == p]$GrowthRate,
                 .expected_curved_rate(listed), tolerance = 1e-10,
                 info = sprintf("period '%s'", p))
  }
})


test_that("get_period_timepoints reports a window with no measurements as n = 0", {
  tp <- get_period_timepoints(se_tc_small, list(nope = c(1000, 2000)), "LogFoldChange")
  expect_equal(tp$n, 0L)
  expect_equal(tp$timepoints, "")
})


test_that("get_period_timepoints defaults lfc_assay to the time-course profile", {
  # The two-argument form is what the incucyte report calls, so it must be covered.
  expected <- get_period_timepoints(se_tc_small, periods_std, "LogFoldChange")
  expect_equal(get_period_timepoints(se_tc_small, periods_std), expected)
})


test_that("get_period_timepoints rejects malformed periods", {
  expect_error(get_period_timepoints(se_tc_small, list(bad = c(48, 24)), "LogFoldChange"),
               regexp = "window\\[1L\\] < window\\[2L\\]")
  expect_error(get_period_timepoints(se_tc_small, list(c(0, 24)), "LogFoldChange"),
               regexp = "names")
  expect_error(get_period_timepoints(se_tc_small, list(bad = c(0, Inf)), "LogFoldChange"),
               regexp = "finite")
})


test_that("compute_growth_rates refuses to normalize against a control that is not growing", {
  se <- .make_tc_declining_ctrl_se()
  periods <- list(early = c(0, 48), late = c(48, 96))
  norm_map <- c(early = "early", late = "late")

  expect_warning(
    res <- compute_growth_rates(se, periods = periods, normalization_map = norm_map),
    "not positive"
  )
  res <- data.table::as.data.table(res)

  late <- res[period == "late" & DrugName == "DrugA"]
  early <- res[period == "early" & DrugName == "DrugA"]

  # The denominator is what is unusable, not the measurement: the treated arm's own growth rate
  # stays, and rate_0 stays visible so a reader can see why the ratio is missing.
  expect_true(all(late$rate_0 <= 0))
  expect_true(all(is.na(late$NormalizedGrowthRate)))
  expect_true(all(is.finite(late$GrowthRate)))

  # A healthy window in the same run is untouched.
  expect_true(all(early$rate_0 > 0))
  expect_true(all(is.finite(early$NormalizedGrowthRate)))
  expect_equal(early$NormalizedGrowthRate, early$GrowthRate / early$rate_0)
})

test_that("compute_growth_rates refuses to normalize against a control that has stopped", {
  # A flat control gives rate_0 == 0 exactly, which is a different failure from a declining one:
  # the ratio is NaN or Inf rather than sign-flipped, and only the `<= 0` guard catches it.
  se <- .make_tc_declining_ctrl_se(late_slope = 0)
  periods <- list(early = c(0, 48), late = c(48, 96))
  norm_map <- c(early = "early", late = "late")

  expect_warning(
    res <- compute_growth_rates(se, periods = periods, normalization_map = norm_map),
    "not positive"
  )
  res <- data.table::as.data.table(res)
  late <- res[period == "late" & DrugName == "DrugA"]

  # lm() on a flat window returns a slope of order 1e-16, not an exact zero.
  expect_true(all(abs(late$rate_0) < sqrt(.Machine$double.eps)))
  expect_true(all(is.na(late$NormalizedGrowthRate)))
  expect_true(all(is.finite(late$GrowthRate)))
})

test_that("compute_growth_rates names the cell line and period it could not normalize", {
  se <- .make_tc_declining_ctrl_se()
  expect_warning(
    compute_growth_rates(se, periods = list(early = c(0, 48), late = c(48, 96)),
                         normalization_map = c(early = "early", late = "late")),
    "'MCF7' in period 'late'"
  )
})


test_that("fit_SE.timecourse records both stages and keeps the input metadata", {
  se_in <- se_tc_small
  S4Vectors::metadata(se_in)$experiment_metadata <- list(title = "time-course test")
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_in,
    periods = periods_std,
    normalization_map = norm_map_std,
    pcutoff = 0.2
  ))
  expect_identical(S4Vectors::metadata(se_fit)$experiment_metadata, list(title = "time-course test"))

  prov <- gDRutils::get_SE_provenance(se_fit)
  step <- prov$steps$growth_rates
  expect_identical(step$settings$periods, periods_std)
  expect_identical(step$settings$normalization_map, norm_map_std)
  expect_identical(step$functions$rate_fn$package, "gDRcore")
  expect_identical(step$functions$rate_fn$captured,
                   list(dur_col = "Duration", lfc_col = "LogFoldChange"))
  expect_match(step$functions$rate_fn$info$description, "lm(LogFoldChange ~ Duration)", fixed = TRUE)

  recipe <- gDRutils::get_fit_provenance(se_fit, "Metrics", "gDR")
  expect_true(recipe$fit_id %in% names(prov$fits$Metrics))
  expect_identical(recipe$fn$name, "fit_drug_response_metrics")
  expect_identical(recipe$fit_args$x_col, "NormalizedGrowthRate")
  expect_identical(recipe$fit_args$pcutoff, 0.2)
  expect_true(gDRutils::check_reproducibility(se_fit)$reproducible)
})


test_that("fit_SE.timecourse rejects fit_args with the default fit", {
  expect_error(
    fit_SE.timecourse(se_tc_small, periods = periods_std, normalization_map = norm_map_std,
                      fit_args = list(cap = 0.2)),
    "only used with a custom 'fit_fn'"
  )
})


test_that("fit_SE.timecourse passes fit_args to a custom fit function", {
  q_fn <- function(dt, q) list(x_q = stats::quantile(dt$NormalizedGrowthRate, q, names = FALSE))
  se_fit <- suppressWarnings(fit_SE.timecourse(
    se_tc_small,
    periods = periods_std,
    normalization_map = norm_map_std,
    fit_fn = q_fn,
    fit_args = list(q = 0.25)
  ))
  recipe <- gDRutils::get_fit_provenance(se_fit, "Metrics", "custom")
  expect_identical(recipe$fit_args, list(q = 0.25))
  expect_false(is.null(recipe$fn$source))
})


test_that("the two-step time-course workflow records the growth-rate step", {
  se_gr <- growth_rates_to_se(compute_growth_rates(se_tc_small, periods_std, norm_map_std))
  expect_identical(
    names(gDRutils::get_SE_provenance(se_gr)$steps$growth_rates$functions),
    "rate_fn"
  )
})


# ---------------------------------------------------------------------------
# Plate-level normalization: noise-free plates whose controls grow at different
# rates, each treated well growing at a fixed fraction of its own plate's control.
# ---------------------------------------------------------------------------
.make_tc_plates_se <- function(ctrl_rates = c(PL01 = 1, PL02 = 0.5), fraction = 0.5,
                               treated_only = character(0), durs = c(0, 6, 12, 18)) {
  rows <- data.table::rbindlist(lapply(names(ctrl_rates), function(pl) {
    arms <- data.table::data.table(DrugName = c("DMSO", "DrugA"), Concentration = c(0, 1),
                                   rate = ctrl_rates[[pl]] * c(1, fraction))
    if (pl %in% treated_only) arms <- arms[DrugName != "DMSO"]
    data.table::CJ(arm = seq_len(NROW(arms)), Duration = durs, WellRow = c("A", "B"))[,
      `:=`(DrugName = arms$DrugName[arm], Concentration = arms$Concentration[arm],
           LogFoldChange = arms$rate[arm] * Duration / 24, Barcode = pl,
           WellColumn = as.character(arm), CellLineName = "MCF7")][, arm := NULL]
  }))
  bm <- BumpyMatrix::splitAsBumpyMatrix(rows, row = paste0(rows$DrugName, "|MCF7"),
                                        col = rows$Barcode)
  SummarizedExperiment::SummarizedExperiment(assays = list(LogFoldChange = bm))
}

test_that("compute_growth_rates normalizes each well to the control of its own plate", {
  gr <- compute_growth_rates(.make_tc_plates_se(), list(early = c(0, 24)),
                             c(early = "early"))
  treated <- gr[DrugName == "DrugA"]
  # the raw rates differ twofold between the plates; relative to their own controls they do not
  expect_equal(treated$sd_GrowthRate, stats::sd(c(1, 1, 0.5, 0.5) * 0.5))
  expect_equal(treated$NormalizedGrowthRate, 0.5)
  expect_equal(treated$sd_NormalizedGrowthRate, 0)
  expect_equal(treated$rate_0, 0.75)
})

test_that("compute_growth_rates gives the pooled ratio on a single plate", {
  gr <- compute_growth_rates(.make_tc_plates_se(ctrl_rates = c(PL01 = 0.8), fraction = 0.25),
                             list(early = c(0, 24)), c(early = "early"))
  treated <- gr[DrugName == "DrugA"]
  expect_equal(treated$NormalizedGrowthRate, treated$GrowthRate / treated$rate_0)
  expect_equal(treated$NormalizedGrowthRate, 0.25)
})

test_that("compute_growth_rates weights control arms equally on a single plate", {
  # vehicle in 2 wells, untreated in 6: a mean over wells (0.7) would differ from the pooled 0.8
  arms <- data.table::data.table(DrugName = c("vehicle", "untreated", "DrugA"),
                                 Concentration = c(0, 0, 1), rate = c(1, 0.6, 0.4), n = c(2, 6, 2))
  rows <- data.table::rbindlist(lapply(seq_len(NROW(arms)), function(a) {
    data.table::CJ(Duration = c(0, 6, 12, 18), w = seq_len(arms$n[a]))[,
      `:=`(DrugName = arms$DrugName[a], Concentration = arms$Concentration[a],
           LogFoldChange = arms$rate[a] * Duration / 24, Barcode = "PL01",
           WellRow = LETTERS[w], WellColumn = as.character(a), CellLineName = "MCF7")][, w := NULL]
  }))
  bm <- BumpyMatrix::splitAsBumpyMatrix(rows, row = paste0(rows$DrugName, "|MCF7"),
                                        col = rows$Barcode)
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(LogFoldChange = bm))
  treated <- compute_growth_rates(se, list(early = c(0, 24)), c(early = "early"))[DrugName == "DrugA"]
  expect_equal(treated$rate_0, 0.8)
  expect_equal(treated$NormalizedGrowthRate, 0.5)
})

test_that("compute_growth_rates falls back to the pooled control for a plate without one", {
  se <- .make_tc_plates_se(ctrl_rates = c(PL01 = 1, PL02 = 0.5), treated_only = "PL02")
  expect_warning(
    gr <- compute_growth_rates(se, list(early = c(0, 24)), c(early = "early")),
    "No usable control on the same plate for MCF7 on PL02"
  )
  treated <- gr[DrugName == "DrugA"]
  # PL01 wells: 0.5 / 1; PL02 wells: 0.25 / 1, as the only control (PL01) is the pooled one
  expect_equal(treated$NormalizedGrowthRate, mean(c(0.5, 0.5, 0.25, 0.25)))
})

test_that("compute_growth_rates reports sd_NormalizedGrowthRate on every path", {
  none <- compute_growth_rates(.make_tc_plates_se(), list(early = c(0, 24)), c(early = "None"))
  expect_equal(none$sd_NormalizedGrowthRate, none$sd_GrowthRate)
})


# ---------------------------------------------------------------------------
# identifiers: the SE's own, not the session's
# ---------------------------------------------------------------------------

# the same SE with the duration column under another name and the identifiers saying so;
# .tc_session is a session that disagrees with the SE on that one column (the SE stores only
# its duration, so every other identifier is the session's, as it should be)
.tc_session <- list(duration = "Elapsed")
.tc_custom_duration <- function(se, name = "Time_h") {
  assay <- SummarizedExperiment::assay(se, "LogFoldChange")
  SummarizedExperiment::assay(se, "LogFoldChange") <-
    gDRutils::rename_bumpy(assay, c(Duration = name))
  suppressWarnings(gDRutils::set_SE_identifiers(se, list(duration = name)))
}

test_that("get_period_timepoints reads the duration column the SE names, not the session's", {
  custom <- .tc_custom_duration(se_tc_small)
  ref <- get_period_timepoints(se_tc_small, periods_std)
  expect_true(all(ref$n > 0L))

  got <- expect_session_unchanged(suppressWarnings(get_period_timepoints(custom, periods_std)), .tc_session)
  expect_identical(got, ref)
})

test_that("compute_growth_rates reads the duration column the SE names, not the session's", {
  custom <- .tc_custom_duration(se_tc_small)
  ref <- compute_growth_rates(se_tc_small, periods_std, norm_map_std)

  got <- expect_session_unchanged(
    suppressWarnings(compute_growth_rates(custom, periods_std, norm_map_std)), .tc_session
  )
  # the table records the rate function, which names the duration column: compare the data
  data_only <- function(dt) {
    dt <- data.table::copy(dt)
    data.table::setattr(dt, "growth_rates_step", NULL)
    data.table::as.data.table(dt)
  }
  expect_equal(data_only(got), data_only(ref), ignore_attr = TRUE)
})

test_that("fit_SE.timecourse fits an SE that names its duration column differently", {
  custom <- .tc_custom_duration(se_tc_small)
  ref <- suppressWarnings(fit_SE.timecourse(se_tc_small, periods_std, norm_map_std))

  got <- expect_session_unchanged(
    suppressWarnings(fit_SE.timecourse(custom, periods_std, norm_map_std)), .tc_session
  )
  expect_identical(SummarizedExperiment::assayNames(got), SummarizedExperiment::assayNames(ref))
  expect_identical(
    NROW(gDRutils::convert_se_assay_to_dt(got, "Metrics")),
    NROW(gDRutils::convert_se_assay_to_dt(ref, "Metrics"))
  )
})
