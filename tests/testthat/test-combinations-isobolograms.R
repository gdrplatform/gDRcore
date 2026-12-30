test_that("calculate_isobolograms caps co-dilution points on the co-dilution line", {
  fit <- data.table::data.table(x_inf = 0.1, x_0 = 1, ec50 = 1, h = 2)
  drug_1 <- cbind(fit, cotrt_value = c(0, 1))
  drug_2 <- cbind(fit, cotrt_value = c(0, 1))
  # at 50% the summed concentration is about 3.35, so both drugs are above their caps of 0.8
  codilution <- data.table::data.table(x_inf = c(0.1, 0.1), x_0 = 1, ec50 = 3, h = 2, ratio = c(2, 0.5))

  iso <- calculate_isobolograms(drug_2, drug_1, codilution, isobol_value = 0.5, max1_cap = 0.8, max2_cap = 0.8)
  codil <- iso[iso$fit_type == "by_codil"]

  expect_false(anyNA(codil$conc_1))
  expect_false(anyNA(codil$conc_2))
  # ratio = conc_2 / conc_1, and the point stops at whichever cap it reaches first
  expect_equal(codil$conc_2 / codil$conc_1, codilution$ratio)
  expect_equal(codil$conc_1, c(0.4, 0.8))
  expect_equal(codil$conc_2, c(0.8, 0.4))
})

test_that("get_isocutoffs reads only the rows of its normalization and stops on an unknown one", {
  df_mean <- data.table::data.table(
    normalization_type = c("RV", "RV", "GR", "GR"),
    smooth = c(0.9, 0.35, 0.8, -0.6)
  )
  # RV: from the lowest RV response (0.35 + 0.08, rounded up to 0.05) to 0.8; the GR rows play no part
  expect_equal(unname(get_isocutoffs(df_mean, "RV")), seq(0.45, 0.8, 0.05))
  # GR: the floor of the GR scale (-0.25) is above the lowest GR response
  expect_equal(unname(get_isocutoffs(df_mean, "GR")), seq(-0.25, 0.8, 0.05))
  expect_null(get_isocutoffs(df_mean[df_mean$smooth > 0.7], "RV"))
  expect_error(get_isocutoffs(df_mean, "EI"), "get_isocutoffs\\(\\) has no formula for the normalization 'EI'")
})
