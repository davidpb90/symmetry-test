test_that("every scenario draws an n x d matrix in the dimensions it is defined for", {
  for (i in seq_len(nrow(scenarios))) {
    for (d in as.integer(strsplit(scenarios$dims[i], ",")[[1]])) {
      x <- sample_scenario(scenarios$scenario[i], 25, d)
      expect_equal(dim(x), c(25, d))
      expect_true(all(is.finite(x)))
    }
  }
  expect_error(sample_scenario("S4", 10, 5), "d = 2")
})

test_that("marginal samplers have the right moments", {
  set.seed(20)
  n <- 2e5
  expect_equal(colMeans(sample_scenario("S1", n, 2)), c(0, 0), tolerance = 0.01)
  expect_equal(colMeans(sample_scenario("S2", n, 2)), c(0.5, 0.5), tolerance = 0.01)
  expect_equal(mean(sample_scenario("A1", n, 2)), 1, tolerance = 0.01) # Weibull(1) = Exp(1)
  expect_equal(mean(sample_scenario("A2", n, 2)), gamma(1.5), tolerance = 0.01)
  expect_equal(mean(sample_scenario("A3", n, 2)), gamma(1.4), tolerance = 0.01)
  expect_equal(mean(sample_scenario("A4", n, 2)), 1, tolerance = 0.01)
  expect_equal(mean(sample_scenario("A5", n, 2)), 10, tolerance = 0.01)
})

test_that("normal and mixture samplers have the thesis's covariances and weights", {
  set.seed(21)
  n <- 2e5
  expect_equal(stats::cov(sample_scenario("S3", n, 2)), sigma0, tolerance = 0.02)
  expect_equal(stats::cov(sample_scenario("S3", n, 5)), sigma5, tolerance = 0.02)
  x4 <- sample_scenario("S4", n, 2)
  expect_equal(mean(x4[, 1] > 0), 0.5, tolerance = 0.01)
  expect_equal(stats::cov(x4[x4[, 1] > 0, ]), sigma1, tolerance = 0.03)
  x6 <- sample_scenario("A6", n, 2)
  expect_equal(mean(x6[, 1] > 0), 0.4, tolerance = 0.01)
  expect_equal(colMeans(x6), 0.4 * c(10, 10) + 0.6 * c(-10, -10), tolerance = 0.01)
  x7 <- sample_scenario("A7", n, 2)
  expect_equal(colMeans(x7), 0.4 * c(1, 1) + 0.6 * c(-1, -1), tolerance = 0.03)
})

test_that("A8 (S5) is (U . e1) U: in d = 2 a circle of radius 1/2 about (1/2, 0)", {
  set.seed(22)
  x <- sample_scenario("A8", 1000, 2)
  expect_equal(sqrt((x[, 1] - 0.5)^2 + x[, 2]^2), rep(0.5, 1000))
  expect_identical(
    {
      set.seed(1)
      sample_scenario("S5", 10, 5)
    },
    {
      set.seed(1)
      sample_scenario("A8", 10, 5)
    }
  )
  x5 <- sample_scenario("A8", 1000, 5)
  expect_true(all(x5[, 1] >= 0))
})

test_that("S6 has mean zero, uniform directions and no central symmetry", {
  set.seed(23)
  n <- 2e5
  for (d in c(2, 5)) {
    x <- sample_scenario("S6", n, d)
    expect_equal(colMeans(x), rep(0, d), tolerance = 0.01)
    u <- x / sqrt(rowSums(x^2))
    expect_equal(colMeans(u), rep(0, d), tolerance = 0.01)
    # the distance from the origin depends on the side: near +e1 the radius
    # profile is 1.9, near -e1 it is 0.1
    r <- sqrt(rowSums(x^2))
    expect_gt(mean(r[u[, 1] > 0.95]) - mean(r[u[, 1] < -0.95]), 1)
  }
  r <- s6_radius(runif_sphere(1e5, 5))
  expect_gte(min(r), 0.1 - 1e-9)
  expect_lte(max(r), 1.9 + 1e-9)
})
