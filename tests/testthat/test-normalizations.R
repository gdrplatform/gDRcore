# The normalizations of the fit steps come from the record of the experiment type, and a
# normalization that a step does not know is reported by name, never dropped without a word.

# An Averaged assay of one drug and one cell line, a decreasing curve for each normalization
.averaged_se <- function(norm_types, ec50 = 0.1, h = 1.5) {
  conc <- 10^seq(-3, 1, length.out = 9)
  rows <- data.table::CJ(row = "DRUG_A", column = "CL_1", normalization_type = norm_types,
                         Concentration = conc)
  rows[, x := 1 / (1 + (Concentration / ec50)^h)]
  rows[, x_std := 0]
  data_cols <- setdiff(names(rows), c("row", "column"))
  bumpy <- BumpyMatrix::splitAsBumpyMatrix(rows[, data_cols, with = FALSE],
                                           row = rows[["row"]], col = rows[["column"]])
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(Averaged = bumpy))
  S4Vectors::metadata(se)$identifiers <- gDRutils::get_env_identifiers()
  se
}

# A type in the single-agent group whose only normalization is EI (enzyme inhibition)
.with_ei_type <- function(code) {
  on.exit(
    if (exists("toy-ei", envir = gDRutils:::.fit_profile_env, inherits = FALSE)) {
      rm(list = "toy-ei", envir = gDRutils:::.fit_profile_env)
    },
    add = TRUE
  )
  gDRutils::with_experiment_types({
    gDRutils::register_fit_profile("toy-ei", slicing_cols = "normalization_type",
                                   slicing_values = "EI", input_assay = "Averaged")
    gDRutils::register_experiment_type(
      name = "toy-ei", key = "tei", group = gDRutils::get_supported_experiments("sa"),
      nested_roles = "concentration",
      assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
      fit_profiles = "toy-ei",
      normalizations = list(
        list(id = "EI", label = "Enzyme inhibition (fraction)",
             description = "Supplied by the user in the Normalized assay",
             direction = "lower_is_stronger", unit = "dimensionless")
      )
    )
    code
  })
}

test_that(".resolve_normalizations takes the declared normalizations and names the others", {
  sa <- gDRutils::get_supported_experiments("sa")
  expect_identical(.resolve_normalizations(NULL, sa), gDRutils::get_experiment_normalizations(sa))
  expect_identical(.resolve_normalizations("GR", sa), "GR")
  expect_error(.resolve_normalizations(c("RV", "EI"), sa, "curve_type"),
               "curve_type 'EI': the experiment type 'single-agent' declares only RV, GR",
               fixed = TRUE)
  expect_error(.resolve_normalizations(character(0), sa), "normalization_types")
})

test_that(".combo_normalizations warns about the normalizations it has no formula for", {
  expect_silent(out <- .combo_normalizations(c("GR", "RV"), "step()"))
  expect_identical(out, c("GR", "RV"))
  expect_warning(out <- .combo_normalizations(c("RV", "EI"), "step()"),
                 "step() computes only the normalizations RV, GR; 'EI' not computed",
                 fixed = TRUE)
  expect_identical(out, "RV")
  expect_warning(
    out <- .fit_combo_series(data.table::data.table(conc = 1, x = 1, normalization_type = c("RV", "EI")),
                             "conc", e_0 = 1, GR_0 = 1, normalization_type = c("RV", "EI"), cap = 0.1),
    "'EI' not computed"
  )
})

test_that(".combo_normalizations stops, naming the type, when none of the normalizations is left", {
  expect_error(.combo_normalizations("EI", "step()", "toy-combo"),
               "step() computes only the normalizations RV, GR; the experiment type 'toy-combo' gives 'EI'",
               fixed = TRUE)
  expect_error(.combo_normalizations(c("EI", "EI"), "step()"),
               "step() computes only the normalizations RV, GR; 'EI', so there is nothing to compute",
               fixed = TRUE)
  expect_error(
    .fit_combo_series(data.table::data.table(conc = 1, x = 1, normalization_type = "EI"),
                      "conc", e_0 = 1, GR_0 = 1, normalization_type = "EI", cap = 0.1),
    "nothing to compute"
  )
})

test_that("the combination steps stop on a normalization the combination type does not declare", {
  mae <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")
  se <- mae[[gDRutils::get_supported_experiments("combo")]][1, 1]
  expect_error(fit_SE.combinations(se, normalization_types = c("RV", "EI")),
               "normalization_types 'EI': the experiment type 'combination' declares only RV, GR",
               fixed = TRUE)
  expect_error(apply_combo_sa_fits(se, normalization_types = "EI"), "'EI'")
})

test_that("fit_SE reports the rows of a normalization the type does not declare", {
  se <- .averaged_se(c("RV", "EI"))
  expect_warning(out <- fit_SE(se, data_type = gDRutils::get_supported_experiments("sa")),
                 "normalization_type 'EI'")
  metrics <- gDRutils::convert_se_assay_to_dt(out, "Metrics")
  expect_identical(unique(metrics$normalization_type), "RV")
  # an explicit curve_type picks a subset on purpose and is not warned about
  expect_no_warning(fit_SE(se, data_type = gDRutils::get_supported_experiments("sa"),
                           curve_type = "RV"),
                    message = "normalization_type")
})

test_that("fit_SE fits the normalization that a registered type declares", {
  .with_ei_type({
    out <- fit_SE(.averaged_se("EI"), data_type = "toy-ei")
    metrics <- gDRutils::convert_se_assay_to_dt(out, "Metrics")
    expect_identical(unique(metrics$normalization_type), "EI")
    expect_equal(metrics$ec50, 0.1, tolerance = 1e-3)
    expect_error(fit_SE(.averaged_se("EI"), data_type = "toy-ei", curve_type = "RV"),
                 "curve_type 'RV': the experiment type 'toy-ei' declares only EI", fixed = TRUE)
  })
})
