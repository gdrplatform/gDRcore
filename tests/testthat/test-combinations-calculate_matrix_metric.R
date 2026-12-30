test_that("calculate_HSA works as expected", {
  n <- 10
  sa1 <- data.table::data.table(conc = seq(n), conc2 = rep(0, n), smooth = seq(n))
  sa2 <- data.table::data.table(conc = rep(0, n), conc2 = seq(n), smooth = seq(n))
  hsa <- calculate_HSA(sa1, "conc", sa2, "conc2", "RV")
  expect_equal(dim(hsa), c(100, 5))
})

test_that("calculate_Bliss works as expected", {
  n <- 10
  sa1 <- data.table::data.table(conc = seq(n), conc2 = rep(0, n), smooth = seq(n))
  sa2 <- data.table::data.table(conc = rep(0, n), conc2 = seq(n), smooth = seq(n))
  bliss <- calculate_Bliss(sa1, "conc", sa2, "conc2", "RV")
  expect_equal(dim(bliss), c(100, 5))
})

test_that(".calculate_matrix_metric works as expected", {
  n <- 10
  sa1 <- data.table::data.table(conc = seq(n), conc2 = rep(0, n), smooth = seq(n))
  sa2 <- data.table::data.table(conc = rep(0, n), conc2 = seq(n), smooth = seq(n))
  obs <- .calculate_matrix_metric(sa1, series_id1 = "conc", sa2, series_id2 = "conc2",
                                            "smooth", sum, measured_col = "smooth")
  expect_equal(dim(obs), c(n ^ 2, 5))

  # Validates data.
  temp1 <- sa2
  temp2 <- sa1
  expect_error(
    .calculate_matrix_metric(temp1, series_id1 = "conc", temp2,
                                       series_id2 = "conc2", "smooth", sum, measured_col = "smooth")
  )
})

test_that("calculate_HSA and calculate_Bliss stop on a normalization they have no formula for", {
  sa1 <- data.table::data.table(conc = 1:3, conc2 = 0, smooth = c(0.9, 0.5, 0.2))
  sa2 <- data.table::data.table(conc = 0, conc2 = 1:3, smooth = c(0.8, 0.6, 0.1))
  expect_error(calculate_HSA(sa1, "conc", sa2, "conc2", "EI"), "no formula for the normalization 'EI'")
  expect_error(calculate_Bliss(sa1, "conc", sa2, "conc2", "EI"), "no formula for the normalization 'EI'")
  # the names of the metric columns stand for their normalizations
  expect_equal(calculate_Bliss(data.table::copy(sa1), "conc", data.table::copy(sa2), "conc2", "GRvalue"),
               calculate_Bliss(data.table::copy(sa1), "conc", data.table::copy(sa2), "conc2", "GR"))
})

test_that("the Bliss and HSA expectations come from one formula per normalization", {
  x <- c(0.9, 0.5, -0.2, 0.3)
  y <- c(0.8, 0.4, 0.6, -0.1)
  expect_equal(.expected_hsa(x, y, "RV"), pmin(x, y))
  expect_equal(.expected_bliss(x, y, "RV"), c(0.72, 0.2, -0.2, -0.1))
  gr <- .expected_bliss(x, y, "GR")
  expect_equal(gr[1:2], 2 ^ (log2(x[1:2] + 1) * log2(y[1:2] + 1)) - 1)
  # a negative response gives the stronger agent, not a product that would read as synergy
  expect_equal(gr[3:4], c(-0.2, -0.1))
  expect_error(.expected_bliss(x, y, "EI", "a step"), "a step has no formula for the normalization 'EI'")
})

test_that("bliss_fit_fn and hss_fit_fn use the formulas of calculate_Bliss and calculate_HSA", {
  dt <- data.table::data.table(
    normalization_type = "RV",
    Concentration = c(0, 1, 0, 1),
    Concentration_2 = c(0, 0, 1, 1),
    x = c(1, -0.1, 0.5, -0.3)
  )
  # a negative single-agent response: Bliss expects the stronger agent (-0.1), not -0.1 * 0.5
  expect_equal(bliss_fit_fn(dt)$bliss_excess_mean, -0.1 - -0.3)
  expect_equal(hss_fit_fn(dt)$hss_excess_mean, -0.1 - -0.3)

  dt$normalization_type <- "EI"
  expect_error(bliss_fit_fn(dt), "bliss_fit_fn\\(\\) has no formula for the normalization 'EI'")
  expect_error(hss_fit_fn(dt), "hss_fit_fn\\(\\) has no formula for the normalization 'EI'")
  # also when there are no combination points to score
  expect_error(bliss_fit_fn(dt[dt$Concentration_2 == 0, ]), "normalization 'EI'")
})
