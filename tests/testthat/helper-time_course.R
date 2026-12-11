####
# The reference plate of the time-course tests, computed by hand.
#
# Each well grows exponentially,
#   readout(t) = scale * 1000 * 2^(t / 24 * (g - E_A - E_B)),   E = c / (c + potency),
# where g is the growth of the plate in doublings per day (1 unless a test says
# otherwise) and E_A, E_B the effects of the two drugs (0 for the vehicle). So the RV of
# a well against the vehicle of the same plate, cell line and time is
#   RV(t) = 2^(-E t / 24),         E = E_A + E_B,
# and the LogFoldChange of a well is linear in t with the slope (g - E) / 24 per hour, that is
# g - E doublings per day, while the vehicle wells have g. The GR of a window (the same for every
# window, as the growth is exponential) is therefore
#   GR is 2^((g - E) / g) - 1.
# The wells that matter:
#   DrugA at 0.1 (potency 0.1, E = 0.5):          RV(48 h) = 0.5,   GR = 2^0.5 - 1 = 0.4142
#   DrugB at 1 (potency 1, E = 0.5), the partner alone: the same numbers
#   DrugA at 0.1 with DrugB at 1, the arm (E = 1): RV(48 h) = 0.25,  GR = 2^0 - 1 = 0
# Two plates: P2 reads 1.5 times the signal of P1, so that a vehicle pooled over the plates is wrong.
# The frames are every 12 h from 0 to 72 h.
####

# potency of DrugB by cell line: DrugB is more potent in CL2
.tc_potency <- function(drug, cell_line = "CL1") {
  b <- unname(c(CL1 = 1, CL2 = 0.25)[cell_line])
  ifelse(drug == "vehicle", Inf, ifelse(drug == "DrugA", 0.1, b))
}

# the effect E of a drug: the concentration over the sum of concentration and potency
.tc_effect <- function(conc, drug, cell_line = "CL1") conc / (conc + .tc_potency(drug, cell_line))

.tc_layout <- function(barcode, scale = 1, cell_line = "CL1", reps = 2L) {
  layout <- rbind(
    data.table::data.table(Gnumber = "vehicle", Concentration = 0, Gnumber_2 = "vehicle",
                           Concentration_2 = 0, replicate = 1:4),
    data.table::CJ(Gnumber = c("DrugA", "DrugB"), Concentration = c(0.01, 0.1, 1, 10),
                   Gnumber_2 = "vehicle", Concentration_2 = 0, replicate = seq_len(reps)),
    data.table::CJ(Gnumber = "DrugA", Concentration = c(0.01, 0.1, 1, 10),
                   Gnumber_2 = "DrugB", Concentration_2 = 1, replicate = seq_len(reps))
  )
  layout[, `:=`(
    WellRow = LETTERS[(seq_len(.N) - 1) %/% 12 + 1],
    WellColumn = as.character((seq_len(.N) - 1) %% 12 + 1),
    DrugName = Gnumber, DrugName_2 = Gnumber_2,
    drug_moa = "unknown", drug_moa_2 = "unknown",
    clid = cell_line, CellLineName = cell_line, Barcode = barcode, scale = scale
  )]
  layout
}

# raw input of two plates per cell line read every 12 h up to 72 h; growth: doublings per day of
# the vehicle of each plate (P1, P2)
.tc_input <- function(frames = seq(0, 72, 12), growth = c(P1 = 1, P2 = 1), cell_lines = "CL1",
                      reps = 2L) {
  one <- function(barcode, scale, cell_line) {
    layout <- .tc_layout(barcode, scale, cell_line, reps)
    g <- growth[[sub("_.*$", "", barcode)]]
    dt <- layout[, list(Duration = frames), by = names(layout)]
    dt[, ReadoutValue := scale * 1000 * 2 ^ (Duration / 24 * (
      g - .tc_effect(Concentration, Gnumber, CellLineName) -
        .tc_effect(Concentration_2, Gnumber_2, CellLineName)
    ))]
    dt[, c("replicate", "scale") := NULL]
    dt[]
  }
  data.table::rbindlist(lapply(cell_lines, function(cl) {
    suffix <- if (cl == "CL1") "" else paste0("_", cl)
    data.table::rbindlist(list(one(paste0("P1", suffix), 1, cl), one(paste0("P2", suffix), 1.5, cl)))
  }))
}

# the RV and the GR that the plate has by construction in a window (half-open [start, end)): the
# mean over the frames of the window of 2^(-E t / 24), and 2^(1 - E / g) - 1; both rounded to 4 digits
.tc_analytic <- function(dt, window, growth = 1, frames = seq(0, 72, 12)) {
  inside <- frames[frames >= window[1] & frames < window[2]]
  e <- .tc_effect(dt$Concentration, dt$DrugName, dt$CellLineName) +
    .tc_effect(dt$Concentration_2, dt$DrugName_2, dt$CellLineName)
  list(
    RV = round(vapply(e, function(x) mean(2 ^ (-x * inside / 24)), numeric(1)), 4),
    GR = round(2 ^ (1 - e / growth) - 1, 4)
  )
}

.tc_periods <- list(early = c(0, 48), late = c(48, 96))

.tc_se <- function(input = .tc_input()) {
  input <- data.table::copy(input)
  # identify_data_type() adds it in the pipeline
  input[, record_id := .I]
  suppressMessages(create_SE(input, data_type = gDRutils::get_supported_experiments("time-course")))
}

# the value and the messages of the warnings of an expression, which does not stop at the first one
.tc_warnings <- function(expr) {
  messages <- character(0)
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = messages)
}

# the Normalized assay of the plate for the windows, as a table
.tc_normalized <- function(input = .tc_input(), periods = .tc_periods) {
  se <- normalize_SE(.tc_se(input), data_type = gDRutils::get_supported_experiments("time-course"),
                     periods = periods)
  data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Normalized"))
}

# The Hill fit of a plate without noise makes the solver warn (it falls back to L-BFGS-B, and some of the
# steps it tries give NaNs); this is not what the tests are about, and the other warnings stay.
.tc_quiet <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (grepl("NaNs produced|L-BFGS-B uses", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# the steps one after another on the plate
.tc_fitted <- function(input = .tc_input(), periods = .tc_periods, ...) {
  tc <- gDRutils::get_supported_experiments("time-course")
  se <- normalize_SE(.tc_se(input), data_type = tc, periods = periods)
  se <- average_SE(se, data_type = tc)
  .tc_quiet(fit_SE(se, data_type = tc, ...))
}

# the Metrics assay of an SE as a table
.tc_metrics_of <- function(se) {
  data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, "Metrics"))
}
