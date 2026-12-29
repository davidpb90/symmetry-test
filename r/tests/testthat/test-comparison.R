test_that("HKM statistic matches its integral definition", {
  # T = int (n^{-1/2} sum sin(t'Y_j))^2 exp(-a|t|^2) dt, by Monte Carlo
  # over t ~ N(0, I / (2a)) with the Gaussian normalising constant
  set.seed(30)
  x <- sample_scenario("A4", 40, 2)
  a <- 1
  res <- hkm_test(x, a = a, B = 10)
  y <- sweep(x, 2, colMeans(x))
  s <- crossprod(y) / nrow(x)
  e <- eigen(s, symmetric = TRUE)
  ys <- y %*% e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors)
  tt <- matrix(stats::rnorm(4e5), ncol = 2) / sqrt(2 * a)
  integrand <- (colSums(sin(ys %*% t(tt))) / sqrt(nrow(x)))^2
  mc <- mean(integrand) * (pi / a)^(2 / 2)
  expect_equal(res$statistic, mc, tolerance = 0.02)
})

test_that("HKM is affine invariant", {
  set.seed(31)
  x <- sample_scenario("A2", 50, 3)
  a <- matrix(c(2, 1, 0, 0, 1, 0, 1, 0, 3), 3)
  set.seed(1)
  r1 <- hkm_test(x, B = 50)
  set.seed(1)
  r2 <- hkm_test(sweep(x %*% a, 2, c(5, -1, 2), `+`), B = 50)
  expect_equal(r1$statistic, r2$statistic)
  expect_equal(r1$critical, r2$critical)
})

test_that("HKM permutation statistic equals T when the signs keep the mean at zero", {
  # with an exactly symmetric sample and U = 1, Zbar = 0 and T^P = T
  set.seed(32)
  y <- matrix(stats::rnorm(30), 15)
  x <- rbind(y, -y)
  res <- hkm_test(x, B = 20)
  expect_equal(res$statistic, 0, tolerance = 1e-12)
})

test_that("DGC depth is near 1/2 for symmetric data and the test runs in d = 2 and 5", {
  set.seed(33)
  x <- sample_scenario("S3", 100, 2)
  res <- dgc_test(x, B = 30)
  expect_gte(res$statistic, 0.4)
  expect_lte(res$statistic, 0.5)
  res5 <- dgc_test(sample_scenario("S1", 40, 5), B = 10)
  expect_true(res5$p_value >= 0 && res5$p_value <= 1)
})
