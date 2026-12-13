# The nested identifiers, the group of an experiment (data_model) and the check of the groups
# read the experiment-type registry of gDRutils. The records name identifier ROLES; resolve_roles()
# turns them into column names, with the identifiers of the session for a table and with the ones
# stored in the object for a SummarizedExperiment.
#
# Custom names are tested at the level of the SESSION (set_env_identifier() and
# local_identifiers()), not as names stored inside objects.

.custom_ids <- list(
  drug = "DrugID", concentration = "Dose", concentration2 = "Dose_2", duration = "Time_h"
)

# the default column of each role of .custom_ids
.default_cols <- function() unlist(gDRutils::get_default_identifiers()[names(.custom_ids)])

# `dt` with the default columns named as in `.custom_ids`
.to_custom_names <- function(dt) {
  dt <- data.table::copy(dt)
  from <- .default_cols()
  to <- unlist(.custom_ids)
  have <- from %in% names(dt)
  data.table::setnames(dt, unname(from[have]), unname(to[have]))
  dt
}

# a table processed under the default session identifiers
.run_default <- function(raw) {
  gDRutils::local_identifiers(gDRutils::get_default_identifiers()[names(.custom_ids)])
  purrr::quietly(runDrugResponseProcessingPipeline)(
    data.table::copy(raw), nested_confounders = "Barcode"
  )$result
}

# the same table with the columns and the session renamed to .custom_ids
.run_custom <- function(raw) {
  gDRutils::local_identifiers(.custom_ids)
  purrr::quietly(runDrugResponseProcessingPipeline)(
    .to_custom_names(raw), nested_confounders = "Barcode"
  )$result
}

# the assays of an experiment as tables whose columns carry the default names again
.assay_with_default_names <- function(se, assay) {
  dt <- data.table::as.data.table(gDRutils::convert_se_assay_to_dt(se, assay))
  from <- c(unlist(.custom_ids), paste0("i.", unlist(.custom_ids)))
  to <- c(.default_cols(), paste0("i.", .default_cols()))
  have <- from %in% names(dt)
  data.table::setnames(dt, unname(from[have]), unname(to[have]))
  # a run-specific identifier, not a result
  dt[, setdiff(names(dt), "record_id"), with = FALSE]
}

expect_same_results_under_custom_session <- function(raw, experiments) {
  reference <- .run_default(raw)
  custom <- .run_custom(raw)
  expect_setequal(names(reference), experiments)
  expect_identical(names(custom), names(reference))
  for (exp_name in names(reference)) {
    expect_identical(
      SummarizedExperiment::assayNames(custom[[exp_name]]),
      SummarizedExperiment::assayNames(reference[[exp_name]])
    )
    for (assay in SummarizedExperiment::assayNames(reference[[exp_name]])) {
      expect_equal(
        .assay_with_default_names(custom[[exp_name]], assay),
        .assay_with_default_names(reference[[exp_name]], assay),
        info = paste(exp_name, assay)
      )
    }
  }
}

.sa_raw <- function() {
  gDRtestData::prepareMergedData(cell_lines[2:3, ], drugs[2:4, ], 0)
}

.combo_raw <- function() {
  concentration <- 10^seq(-3, 0.5, 1)
  df_1 <- gDRtestData::prepareData(cell_lines[7, ], drugs[4:5, ], concentration)
  df_2 <- gDRtestData::prepareData(cell_lines[cell_lines$clid %in% df_1$clid, ], drugs[21, ], concentration)
  df_2 <- changeColNames(df_2, drugs, "_2")
  layout <- df_1[df_2, on = intersect(names(df_1), names(df_2)), allow.cartesian = TRUE]
  gDRtestData::generate_response_data(layout, 0)
}

.time_course_raw <- function() {
  layout <- rbind(
    data.table::data.table(Gnumber = "vehicle", Concentration = 0, replicate = 1:4),
    data.table::CJ(Gnumber = c("DrugA", "DrugB"), Concentration = c(0.01, 0.1, 1, 10), replicate = 1:2)
  )
  layout[, `:=`(WellRow = LETTERS[seq_len(.N)], WellColumn = "1", DrugName = Gnumber,
                drug_moa = "unknown", clid = "CL1", CellLineName = "CL1", Barcode = "PLATE1")]
  raw <- layout[, .(Duration = seq(0, 72, 12)), by = names(layout)]
  potency <- c(vehicle = Inf, DrugA = 0.1, DrugB = 1)
  raw[, ReadoutValue := 1000 * 2 ^ (Duration / 24 *
                                      (1 - Concentration / (Concentration + potency[Gnumber])))]
  raw[, replicate := NULL]
  raw[]
}

####
# the function that resolves roles
####

test_that("resolve_roles reads the session, an object or an explicit list", {
  roles <- c("concentration", "concentration2")
  expect_identical(resolve_roles(roles), c("Concentration", "Concentration_2"))
  expect_identical(resolve_roles("concentration"), "Concentration")
  expect_identical(resolve_roles(character(0)), character(0))

  se <- gDRutils::get_synthetic_data("finalMAE_small")[[1]]
  gDRutils::local_identifiers(.custom_ids)
  # a table answers with the names of the session, an object with the names it stores
  expect_identical(resolve_roles(roles), c("Dose", "Dose_2"))
  expect_identical(resolve_roles(roles, se = se), c("Concentration", "Concentration_2"))
  expect_identical(
    resolve_roles(roles, se = se),
    as.character(unlist(gDRutils::get_SE_identifiers(se, roles, simplify = FALSE)))
  )
  # an explicit list wins, and the order of the roles is the order of the result
  explicit <- list(duration = "t", concentration = "c", drug = "d")
  expect_identical(resolve_roles(c("duration", "concentration"), identifiers = explicit), c("t", "c"))
  expect_identical(resolve_roles("duration", se = se, identifiers = explicit), "t")
  expect_error(resolve_roles(c("duration", "concentration2"), identifiers = explicit),
               "lacks the role.*concentration2")
  expect_error(resolve_roles(1), "character")
  expect_error(resolve_roles("concentration", se = "not an object"), "SummarizedExperiment")
})

test_that("resolve_roles keeps every name of a role that has several", {
  gDRutils::local_identifiers(list(barcode = c("Barcode", "Plate")))
  expect_identical(resolve_roles("barcode"), c("Barcode", "Plate"))
  expect_identical(resolve_roles(c("concentration", "barcode")), c("Concentration", "Barcode", "Plate"))
})

####
# the nested identifiers and the data model of each design
####

test_that("single-agent: nested identifiers and data model follow the session identifiers", {
  sa_name <- gDRutils::get_supported_experiments("sa")
  se <- gDRutils::get_synthetic_data("finalMAE_small")[[sa_name]]
  raw <- .sa_raw()

  # default identifiers
  expect_identical(.get_default_nested_identifiers(data_model = sa_name), "Concentration")
  expect_identical(.get_default_single_agent_nested_identifiers(), "Concentration")
  expect_identical(get_default_nested_identifiers(raw)[[data_model(sa_name)]], "Concentration")
  expect_identical(data_model(raw), sa_name)

  # identifiers of the session
  gDRutils::local_identifiers(.custom_ids)
  custom <- .to_custom_names(raw)
  expect_identical(.get_default_nested_identifiers(data_model = sa_name), "Dose")
  expect_identical(.get_default_single_agent_nested_identifiers(), "Dose")
  expect_identical(get_default_nested_identifiers(custom)[[data_model(sa_name)]], "Dose")
  expect_identical(data_model(custom), sa_name)
  # an object answers with its own names, whatever the session says
  expect_identical(get_default_nested_identifiers(se, data_model(sa_name)), "Concentration")

  expect_same_results_under_custom_session(raw, sa_name)
})

test_that("combination: nested identifiers and data model follow the session identifiers", {
  combo_name <- gDRutils::get_supported_experiments("combo")
  se <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")[[combo_name]]
  raw <- .combo_raw()

  expect_identical(.get_default_nested_identifiers(data_model = combo_name),
                   c("Concentration", "Concentration_2"))
  expect_identical(.get_default_combination_nested_identifiers(), c("Concentration", "Concentration_2"))
  expect_identical(data_model(raw), combo_name)

  gDRutils::local_identifiers(.custom_ids)
  custom <- .to_custom_names(raw)
  expect_identical(.get_default_nested_identifiers(data_model = combo_name), c("Dose", "Dose_2"))
  expect_identical(.get_default_combination_nested_identifiers(), c("Dose", "Dose_2"))
  expect_identical(get_default_nested_identifiers(custom)[[data_model(combo_name)]], c("Dose", "Dose_2"))
  expect_identical(data_model(custom), combo_name)
  expect_identical(get_default_nested_identifiers(se, data_model(combo_name)),
                   c("Concentration", "Concentration_2"))

  expect_same_results_under_custom_session(raw, c(combo_name, gDRutils::get_supported_experiments("sa")))
})

test_that("time-course: nested identifiers and data model follow the session identifiers", {
  tc_name <- gDRutils::get_supported_experiments("time-course")
  raw <- .time_course_raw()

  expect_identical(.get_default_nested_identifiers(data_model = tc_name), c("Concentration", "Duration"))
  expect_identical(.get_default_time_course_nested_identifiers(), c("Concentration", "Duration"))
  expect_identical(data_model(raw), tc_name)

  gDRutils::local_identifiers(.custom_ids)
  custom <- .to_custom_names(raw)
  expect_identical(.get_default_nested_identifiers(data_model = tc_name), c("Dose", "Time_h"))
  expect_identical(.get_default_time_course_nested_identifiers(), c("Dose", "Time_h"))
  expect_identical(get_default_nested_identifiers(custom)[[data_model(tc_name)]], c("Dose", "Time_h"))
  expect_identical(data_model(custom), tc_name)

  expect_same_results_under_custom_session(raw, tc_name)
})

test_that("the nested identifiers are listed by group, in the order of the groups", {
  expect_identical(names(.get_default_nested_identifiers()), names(gDRutils::get_experiment_groups()))
  expect_identical(
    .get_default_nested_identifiers(),
    list(
      "single-agent" = "Concentration",
      combination = c("Concentration", "Concentration_2"),
      "time-course" = c("Concentration", "Duration")
    )
  )
  # co-dilution follows the single-agent data model and is not a group of its own
  cd_name <- gDRutils::get_supported_experiments("cd")
  expect_null(.get_default_nested_identifiers(data_model = cd_name))
  expect_identical(
    .get_default_nested_identifiers(data_model = data_model(cd_name)), "Concentration"
  )
  expect_error(.get_default_nested_identifiers(data_model = "single-a"))
})

####
# the pipeline argument nested_identifiers_l overrides the defaults
####

test_that("nested_identifiers_l still overrides the nested identifiers of the registry", {
  gDRutils::local_identifiers(.custom_ids)
  raw <- .to_custom_names(.sa_raw())

  defaults <- .get_default_nested_identifiers()
  expect_identical(.set_nested_identifiers(NULL), defaults)
  override <- list("single-agent" = "OtherDose")
  expect_identical(.set_nested_identifiers(override), override)

  inl <- prepare_input(raw, nested_confounders = "Barcode", nested_identifiers_l = override)
  expect_identical(inl$nested_identifiers_l, override)
  inl <- prepare_input(raw, nested_confounders = "Barcode")
  expect_identical(inl$nested_identifiers_l, defaults)

  # the pipeline reads the list, not the registry: an override that equals the default changes
  # nothing, another one changes the nested tables of the Averaged assay
  run <- function(...) {
    # the pipeline changes the identifiers of the session (see test-session_scope.R)
    gDRutils::local_identifiers(.custom_ids)
    purrr::quietly(runDrugResponseProcessingPipeline)(
      data.table::copy(raw), nested_confounders = "Barcode", ...
    )$result[[1]]
  }
  reference <- .assay_with_default_names(run(), "Averaged")
  expect_equal(
    .assay_with_default_names(run(nested_identifiers_l = list("single-agent" = "Dose")), "Averaged"),
    reference
  )
  other <- .assay_with_default_names(run(nested_identifiers_l = list("single-agent" = "NoSuchColumn")), "Averaged")
  expect_false(isTRUE(all.equal(other, reference)))
  expect_lt(NROW(other), NROW(reference))

  # a data model that the list leaves out is refused
  expect_error(
    prepare_input(raw, nested_confounders = "Barcode",
                  nested_identifiers_l = list(combination = c("Dose", "Dose_2"))),
    "nested_identifiers_l"
  )
})

####
# groups and registered types
####

test_that("data_model reads the group of the record", {
  expect_identical(data_model("single-agent"), "single-agent")
  expect_identical(data_model("co-dilution"), "single-agent")
  expect_identical(data_model("combination"), "combination")
  expect_identical(data_model("time-course"), "time-course")

  gDRutils::local_experiment_types()
  gDRutils::register_fit_profile("nested-toy-profile", slicing_cols = "normalization_type",
                                 input_assay = "Averaged")
  toy_assays <- list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics")
  # a name that contains the name of another group: a search of the names would find both
  gDRutils::register_experiment_type(
    "combination-toy", "ctoy", nested_roles = c("concentration", "concentration2", "duration"),
    assays = toy_assays, fit_profiles = "nested-toy-profile"
  )
  # a type in a group that exists
  gDRutils::register_experiment_type(
    "single-agent-toy", "satoy", nested_roles = "concentration",
    assays = toy_assays, fit_profiles = "nested-toy-profile", group = "single-agent"
  )
  expect_identical(data_model("combination-toy"), "combination-toy")
  expect_identical(data_model("combination"), "combination")
  expect_identical(data_model("single-agent-toy"), "single-agent")
  expect_error(data_model("ctoy"))

  # the group of a registered type has the nested identifiers of its record, resolved with
  # the identifiers of the session
  ids <- .get_default_nested_identifiers()
  expect_identical(names(ids), names(gDRutils::get_experiment_groups()))
  expect_identical(ids[["combination-toy"]], c("Concentration", "Concentration_2", "Duration"))
  # a group that holds several records stands for the record with the name of the group
  expect_identical(ids[["single-agent"]], "Concentration")
  gDRutils::local_identifiers(.custom_ids)
  expect_identical(
    .get_default_nested_identifiers(data_model = "combination-toy"), c("Dose", "Dose_2", "Time_h")
  )
})

test_that("a group stands for the record that bears its name, otherwise for its first record", {
  gDRutils::local_experiment_types()
  gDRutils::register_fit_profile("nested-toy-profile", slicing_cols = "normalization_type",
                                 input_assay = "Averaged")
  toy_assays <- list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics")
  gDRutils::register_experiment_type(
    "toy-a", "toya", nested_roles = "duration",
    assays = toy_assays, fit_profiles = "nested-toy-profile", group = "toy-group"
  )
  gDRutils::register_experiment_type(
    "toy-b", "toyb", nested_roles = "concentration",
    assays = toy_assays, fit_profiles = "nested-toy-profile", group = "toy-group"
  )
  expect_identical(.group_record("toy-group")[["name"]], "toy-a")
  expect_identical(.get_default_nested_identifiers(data_model = "toy-group"), "Duration")
  expect_identical(data_model("toy-b"), "toy-group")

  # a record that bears the name of its group stands for it, whatever the order of registration
  gDRutils::register_experiment_type(
    "toy-d1", "toyd1", nested_roles = "duration",
    assays = toy_assays, fit_profiles = "nested-toy-profile", group = "toy-d"
  )
  gDRutils::register_experiment_type(
    "toy-d", "toyd", nested_roles = "concentration",
    assays = toy_assays, fit_profiles = "nested-toy-profile"
  )
  gDRutils::register_experiment_type(
    "toy-d2", "toyd2", nested_roles = "duration",
    assays = toy_assays, fit_profiles = "nested-toy-profile", group = "toy-d"
  )
  expect_identical(.group_record("toy-d")[["name"]], "toy-d")
  expect_identical(.get_default_nested_identifiers(data_model = "toy-d"), "Concentration")
  expect_error(.group_record("no-such-group"), "No experiment type")
})

test_that("a group stands for a live record; a legacy record only when the group has no live one", {
  rec <- function(name, group, status) list(name = name, group = group, status = status)
  pick <- function(recs, group) .pick_group_record(recs, group)[["name"]]

  # no record bears the name of the group: the first live record, not the first record
  recs <- list(
    old = rec("old", "g", "legacy"), new = rec("new", "g", "live"), newer = rec("newer", "g", "live"),
    elsewhere = rec("elsewhere", "h", "live")
  )
  expect_identical(pick(recs, "g"), "new")
  expect_identical(pick(recs[c("newer", "old", "new")], "g"), "newer")

  # the record that bears the name of the group wins among the live ones, in any position
  recs <- list(
    old = rec("old", "g", "legacy"), new = rec("new", "g", "live"), g = rec("g", "g", "live")
  )
  expect_identical(pick(recs, "g"), "g")
  expect_identical(pick(recs[c("g", "old", "new")], "g"), "g")

  # a legacy record that bears the name of the group does not stand for it while a live one exists
  recs <- list(g = rec("g", "g", "legacy"), new = rec("new", "g", "live"))
  expect_identical(pick(recs, "g"), "new")

  # a group without a live record falls back to its legacy ones, by the same rule
  legacy_only <- list(old = rec("old", "g", "legacy"), older = rec("older", "g", "legacy"))
  expect_identical(pick(legacy_only, "g"), "old")
  expect_identical(pick(c(legacy_only, list(g = rec("g", "g", "legacy"))), "g"), "g")

  # a record without a status is not live
  no_status <- list(a = list(name = "a", group = "g"), b = rec("b", "g", "live"))
  expect_identical(pick(no_status, "g"), "b")
  expect_error(pick(recs, "no-such-group"), "No experiment type")

  # the registry: the group of single-agent and of the legacy co-dilution is the live single-agent
  # record, and every group has a live record
  expect_identical(.pick_group_record(gDRutils::get_experiment_types(), "single-agent"),
                   .group_record("single-agent"))
  for (g in names(gDRutils::get_experiment_groups())) {
    expect_identical(.group_record(g)[["status"]], "live")
    expect_identical(.group_record(g)[["group"]], g)
  }
  expect_identical(.group_record("single-agent")[["name"]], "single-agent")
})

test_that("validate_data_models_availability checks the groups of the registry", {
  expect_null(validate_data_models_availability("co-dilution", "single-agent"))
  expect_error(validate_data_models_availability("co-dilution", "combination"),
               "lacks information.*single-agent")
  # every group that is missing is named, in the order of the groups
  expect_error(
    validate_data_models_availability(c("time-course", "co-dilution", "combination"), character(0)),
    "single-agent, combination, time-course"
  )
  # a name that is not an experiment type asks for nothing
  expect_null(validate_data_models_availability("not-a-type", character(0)))

  gDRutils::local_experiment_types()
  gDRutils::register_fit_profile("nested-toy-profile", slicing_cols = "normalization_type",
                                 input_assay = "Averaged")
  gDRutils::register_experiment_type(
    "toy-c", "toyc", nested_roles = "concentration",
    assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
    fit_profiles = "nested-toy-profile", group = "toy-group-c"
  )
  expect_error(validate_data_models_availability("toy-c", c("single-agent", "combination")),
               "toy-group-c")
  expect_null(validate_data_models_availability("toy-c", "toy-group-c"))
})
