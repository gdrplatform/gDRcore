# The units of the regression gate of gDRcore (see helper-regression_gate.R for what a unit is).
#
# gDRcore owns the pipeline, so its units are what the pipeline computes: the Normalized, Averaged and
# Metrics assays of twelve datasets regenerated from raw input with the generators of gDRcore (fixed
# seed), with the excess, isobolograms, all_iso_points and scores of their combination experiments, the
# MuSyC fit of one combination dataset (musyc_params, musyc_summary), and the assays of the synthetic
# time-course plate of the pipeline test (RawTreated, Controls and LogFoldChange, and the Normalized,
# Averaged and Metrics that the pipeline makes per window), with the GrowthRates and Metrics of
# fit_SE.timecourse(). The units that only convert a stored object are gDRutils'. The same split as in
# the digest script that the CI pipeline runs outside this package: its "regen::" and "timecourse::" units.

.GATE_ASSAYS <- c("Normalized", "Averaged", "Metrics")
# what fit_SE.combinations() adds to a combination experiment, and the assays of the MuSyC fit
.GATE_COMBO_ASSAYS <- c("excess", "isobolograms", "all_iso_points", "scores")
.GATE_MUSYC_ASSAYS <- c("musyc_params", "musyc_summary")
.GATE_FIT_ASSAYS <- c("Metrics", "GrowthRates", .GATE_COMBO_ASSAYS, .GATE_MUSYC_ASSAYS)
.GATE_SEED <- 2L
.GATE_GENERATORS <- c("generateNoNoiseRawData", "generateNoiseRawData", "generateLigandData", "generateMediumData",
                      "generateComboNoNoiseData", "generateComboNoNoiseData2", "generateComboNoNoiseData3",
                      "generateComboMatrixSmall", "generateComboMatrix", "generateTripleComboMatrix",
                      "generateCodilutionSmall", "generateCodilution")

# The numeric columns that the fits of a unit do not reproduce, so that the gate does not compare them.
# Measured, not assumed: a deterministic relative perturbation of 1e-12 of the normalized viability
# (of the size of the last digits of a double) moves the p_value of the fits of the noise-free
# triple-combination dataset by 1.8 % of the column, and 1e-10 moves its ec50 by 6 % and its p_value
# by 1.4 % (R 4.5.0). On R 4.6.2 a perturbation of 1e-12 also moves the combination experiment of the
# noise-free dataset of generateComboNoNoiseData3: h by 1.6 % and rss by 2.3 % of the column in Metrics,
# and what is made from those fits, bliss_excess by 15 % and hsa_excess by 3.7 % in excess, bliss_score by
# 14 % and hsa_score by 4.2 % in scores; 1e-10 moves no unit there. No other column of the 96 units moves
# beyond its tolerance by either. The curves of these datasets have no noise, so their fitted shapes are
# decided by rounding errors. The gDRcore test of the triple combinations (test-finalMAE_combo.R) does not
# compare ec50 and p_value either.
gate_unreproducible <- function() {
  list("regen::generateTripleComboMatrix::combination::Metrics" = c("ec50", "p_value"),
       "regen::generateComboNoNoiseData3::combination::Metrics" = c("h", "rss"),
       "regen::generateComboNoNoiseData3::combination::excess" = c("bliss_excess", "hsa_excess"),
       "regen::generateComboNoNoiseData3::combination::scores" = c("bliss_score", "hsa_score"))
}
gate_unreproducible_note <- paste(
  "ec50 and p_value of the fits of the noise-free triple-combination data move by 1.8 % (p_value) and 6 % (ec50)",
  "when the normalized viability is perturbed by 1e-12 and 1e-10 relative (R 4.5.0); on R 4.6.2 a perturbation of",
  "1e-12 moves h (1.6 %) and rss (2.3 %) of the combination fits of generateComboNoNoiseData3, and the Bliss and",
  "HSA excess (15 %, 3.7 %) and scores (14 %, 4.2 %) made from them, so they are not compared;",
  "no other column of the 96 units moves beyond its tolerance by such a perturbation")

# What the units depend on besides the code of gDRcore: the synthetic cell lines and drugs that the
# generators read (gDRtestData), and the fit of gDRutils, which every Metrics unit runs. The fixture
# holds them; with the gate on, a test that finds them moved fails (the units say nothing about gDRcore then).
gate_fit_sentinel <- function() {
  dt <- data.table::data.table(Concentration = c(0.001, 0.01, 0.1, 1, 10), x = c(0.95, 0.8, 0.5, 0.2, 0.1),
                               normalization_type = "RV")
  fitted <- gDRutils::fit_drug_response_metrics(dt)
  num <- c("x_mean", "x_AOC", "xc50", "x_max", "ec50", "x_inf", "x_0", "h")
  signif(unlist(as.list(fitted)[num]), 12)
}

gate_inputs <- function() {
  list(gDRtestData = as.character(utils::packageVersion("gDRtestData")),
       cell_lines = gate_fingerprint(data.table::as.data.table(gDRtestData::create_synthetic_cell_lines())),
       drugs = gate_fingerprint(data.table::as.data.table(gDRtestData::create_synthetic_drugs())),
       fit_sentinel = as.list(gate_fit_sentinel()))
}

# the synthetic time-course plate of the pipeline test (test-runDrugResponseProcessingPipeline.R)
gate_time_course_input <- function() {
  layout <- rbind(
    data.table::data.table(Gnumber = "vehicle", Concentration = 0, replicate = 1:4),
    data.table::CJ(Gnumber = c("DrugA", "DrugB"), Concentration = c(0.01, 0.1, 1, 10), replicate = 1:2)
  )
  layout[, `:=`(WellRow = LETTERS[seq_len(.N)], WellColumn = "1", DrugName = Gnumber,
                drug_moa = "unknown", clid = "CL1", CellLineName = "CL1", Barcode = "PLATE1")]
  input_dt <- layout[, .(Duration = seq(0, 72, 12)), by = names(layout)]
  potency <- c(vehicle = Inf, DrugA = 0.1, DrugB = 1)
  input_dt[, ReadoutValue := 1000 * 2 ^ (Duration / 24 * (1 - Concentration / (Concentration + potency[Gnumber])))]
  input_dt[, replicate := NULL]
  input_dt
}

# The objects behind the units, regenerated by the pipeline of the code under test, so this takes a few
# minutes; the caller keeps the result. A named list of SummarizedExperiments by label, with the assays that
# are units: every experiment of the twelve datasets (Normalized, Averaged, Metrics), the time-course plate
# (every assay of the pipeline) and the assays that fit_SE.timecourse() adds, with its Metrics.
gate_objects <- function() {
  objects <- list()
  cell_lines <- gDRtestData::create_synthetic_cell_lines()
  drugs <- gDRtestData::create_synthetic_drugs()
  for (gen in .GATE_GENERATORS) {
    set.seed(.GATE_SEED)
    mae <- suppressWarnings(suppressMessages(get(gen, envir = asNamespace("gDRcore"))(cell_lines, drugs, save = FALSE)))
    for (e in names(MultiAssayExperiment::experiments(mae))) {
      objects[[paste("regen", gen, e, sep = "::")]] <- list(se = mae[[e]], assays = c(.GATE_ASSAYS, .GATE_COMBO_ASSAYS))
    }
  }

  # MuSyC is not a step of the pipeline: it is applied to the combination experiment of one dataset
  combo_label <- paste("regen", "generateComboMatrixSmall", gDRutils::get_supported_experiments("combo"), sep = "::")
  combo <- objects[[combo_label]]$se
  se_musyc <- suppressWarnings(gDRutils::apply_fit(
    combo, gDRcore::musyc_fit_fn, "combination", output_assay = "musyc_params",
    summary_fn = gDRcore::musyc_summary_fn, summary_assay = "musyc_summary", fit_source = "musyc"))
  objects[["musyc::generateComboMatrixSmall::combination"]] <- list(se = se_musyc, assays = .GATE_MUSYC_ASSAYS)

  # the time-course plate: every assay of the pipeline, then the two stages of fit_SE.timecourse()
  tc_name <- gDRutils::get_supported_experiments("time-course")
  # the solver warns on a plate without noise (it falls back to L-BFGS-B): not what the gate is about
  mae <- suppressWarnings(suppressMessages(gDRcore::runDrugResponseProcessingPipeline(gate_time_course_input(),
                                                                                    nested_confounders = "Barcode")))
  se <- mae[[tc_name]]
  objects[["timecourse::pipeline"]] <- list(se = se, assays = SummarizedExperiment::assayNames(se))
  se_fit <- suppressMessages(suppressWarnings(gDRcore::fit_SE.timecourse(
    se, periods = list(early = c(0, 48), late = c(48, 96)), normalization_map = c(early = "None", late = "early"))))
  objects[["timecourse::fit_SE.timecourse"]] <- list(
    se = se_fit,
    assays = c(setdiff(SummarizedExperiment::assayNames(se_fit), SummarizedExperiment::assayNames(se)), "Metrics"))
  objects
}

# The summaries of the units of the code under test, by label.
gate_units <- function(objects = gate_objects()) {
  units <- list()
  for (label in names(objects)) {
    for (a in objects[[label]]$assays) {
      dt <- gate_assay_dt(objects[[label]]$se, a)
      if (!is.null(dt)) units[[paste(label, a, sep = "::")]] <- gate_summarize_unit(dt)
    }
  }
  units
}

# The tables of the identity check (helper-regression_gate_identity.R): the assays of the units that hold fits
# or are made from them (.GATE_FIT_ASSAYS), in full, except the isobolograms: their full tables would be two
# thirds of the reference, and the gate compares their summaries within the tolerance of the combination fits.
.GATE_IDENTITY_ASSAYS <- setdiff(.GATE_FIT_ASSAYS, c("isobolograms", "all_iso_points"))
gate_identity_units <- function(objects = gate_objects()) {
  units <- list()
  for (label in names(objects)) {
    for (a in intersect(objects[[label]]$assays, .GATE_IDENTITY_ASSAYS)) {
      dt <- gate_identity_table(objects[[label]]$se, a)
      if (!is.null(dt)) units[[paste(label, a, sep = "::")]] <- dt
    }
  }
  units
}

# gate_objects() once per test run: the summaries and the identity check read the same objects
.gate_objects_cache <- new.env(parent = emptyenv())
gate_objects_cached <- function() {
  if (is.null(.gate_objects_cache$objects)) .gate_objects_cache$objects <- gate_objects()
  .gate_objects_cache$objects
}
