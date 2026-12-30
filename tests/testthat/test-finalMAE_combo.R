combo_assays <- c("Normalized", "Averaged", "Metrics", "excess", "scores")
# The combination fits differ between platforms by up to about 0.6% (x_AOC_range
# on Linux vs macOS), more than the default tolerance; the regressions these tests
# guard against (the arm fit, CIScore) change smooth and the scores by 1% to 200%.
combo_tolerance <- 1e-2
# The isobolograms are where a fitted surface crosses a response level. Their positions (pos_x) moved
# by 1.4 percent between a Linux build and the stored objects, so they are compared within 5 percent.
iso_assays <- c("isobolograms", "all_iso_points")
iso_tolerance <- 5e-2

test_that("combo_2dose_nonoise: test_synthetic_data", {
  data <- "finalMAE_combo_2dose_nonoise"
  original <- gDRutils::get_synthetic_data(data)

  set.seed(2)
  mae <- purrr::quietly(generateComboNoNoiseData)(
    cell_lines, drugs, FALSE
  )

  test_synthetic_data(original, mae$result, data, assays = combo_assays, tolerance = combo_tolerance)
  test_synthetic_data(original, mae$result, data, assays = iso_assays, tolerance = iso_tolerance)
})

test_that("combo_matrix_small: test_synthetic_data", {
  data <- "finalMAE_combo_matrix_small"
  original <- gDRutils::get_synthetic_data(data)

  set.seed(2)
  mae <- purrr::quietly(generateComboMatrixSmall)(
    cell_lines, drugs, FALSE
  )

  test_synthetic_data(original, mae$result, data, assays = combo_assays, tolerance = combo_tolerance)
  test_synthetic_data(original, mae$result, data, assays = iso_assays, tolerance = iso_tolerance)
})

test_that("combo_triple: test_synthetic_data", {
  data <- "finalMAE_combo_triple"
  original <- gDRutils::get_synthetic_data(data)

  set.seed(2)
  mae <- purrr::quietly(generateTripleComboMatrix)(
    cell_lines, drugs, FALSE
  )

  test_synthetic_data(
    original, mae$result, data, assays = setdiff(combo_assays, c("Metrics", "scores")), tolerance = combo_tolerance
  )
  # CIScore comes from the first isobologram at or above a response level, so a
  # small change in the fits can move it; for the triple combinations it differs
  # by about 3% on average between Linux and macOS
  test_synthetic_data(original, mae$result, data, assays = "scores", tolerance = 5e-2)
  test_synthetic_data(original, mae$result, data, assays = iso_assays, tolerance = iso_tolerance)

  # A co-treatment series takes its x_0 from the single-agent fit of the fixed drug; where that
  # fit does not converge, the series is fitted with a free x_0 (4-parameter Hill). For a few
  # series this depends on the build (4 of 1764 fits on the CI image), so the fit types are
  # compared as a share and the values on the fits of the same type.
  metrics <- lapply(list(original = original, reprocessed = mae$result), function(x) {
    data.table::as.data.table(gDRutils::convert_mae_assay_to_dt(x, "Metrics"))
  })
  expect_identical(NROW(metrics$reprocessed), NROW(metrics$original))
  keys <- intersect(c("rId", "cId", "normalization_type", "fit_source", "dilution_drug", "cotrt_value", "ratio"),
                    names(metrics$original))
  met <- merge(metrics$original, metrics$reprocessed, by = keys, suffixes = c("_original", "_reprocessed"))
  expect_identical(NROW(met), NROW(metrics$original))
  same_type <- met$fit_type_original == met$fit_type_reprocessed
  expect_gte(mean(same_type), 0.99)
  for (metric in c("x_mean", "x_AOC", "x_max", "x_inf")) {
    expect_equal(met[same_type][[paste0(metric, "_reprocessed")]], met[same_type][[paste0(metric, "_original")]],
                 tolerance = combo_tolerance)
  }
  # an xc50 far below the tested doses is -Inf on some builds and a tiny value on others (5 of the
  # fits on the CI image), so the finite xc50 values are compared and the rest as a share
  finite_o <- is.finite(met$xc50_original)
  finite_r <- is.finite(met$xc50_reprocessed)
  expect_gte(mean(finite_o[same_type] == finite_r[same_type]), 0.99)
  both <- same_type & finite_o & finite_r
  expect_equal(met[both]$xc50_reprocessed, met[both]$xc50_original, tolerance = combo_tolerance)
})
