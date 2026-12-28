test_that("the process vector is unchanged when the sample is reflected", {
  # Reflecting every point (x -> 2c - x) reflects the centred sample; for
  # the odd functions used, nu changes sign, so Q_n = nu' C nu is unchanged.
  set.seed(2)
  x <- sample_scenario("A2", 60, 2)
  for (type in c("central", "angular")) {
    b <- default_basis(type, 2)
    nu <- process_vector(standardise_sample(x, type), b)
    nu_ref <- process_vector(standardise_sample(-x + 3, type), b)
    expect_equal(nu_ref, -nu)
  }
})

test_that("the statistic is invariant under the symmetry of the null", {
  # Under a symmetry about the mean, flipping the signs of the centred
  # points does not change the distribution; for the exactly symmetric
  # sample {c + y_i} U {c - y_i}, nu is exactly zero.
  set.seed(3)
  y <- matrix(stats::rnorm(40), 20)
  x <- rbind(y, -y) + 5
  for (type in c("central", "angular")) {
    nu <- process_vector(standardise_sample(x, type), default_basis(type, 2))
    expect_equal(nu, rep(0, length(nu)), tolerance = 1e-12)
  }
})

test_that("the angular standardisation projects the centred points onto the sphere", {
  set.seed(4)
  x <- sample_scenario("S1", 50, 3)
  y <- sweep(x, 2, colMeans(x))
  u <- standardise_sample(x, "angular")
  expect_equal(rowSums(u^2), rep(1, 50))
  expect_equal(u, y / sqrt(rowSums(y^2)))
})

test_that("standardised central sample lies in the cube with max |z_j| = 1", {
  set.seed(5)
  z <- standardise_sample(sample_scenario("A4", 80, 5), "central")
  expect_equal(apply(abs(z), 2, max), rep(1, 5))
})

test_that("symmetrised samples are symmetric about the sample mean", {
  set.seed(6)
  x <- sample_scenario("A4", 30, 2)
  xs <- replicate(4000, symmetrise(x)[1, ])
  expect_equal(rowMeans(xs), colMeans(x), tolerance = 0.05)
  xs <- symmetrise(x, resample = FALSE)
  expect_equal(abs(sweep(xs, 2, colMeans(x))), abs(sweep(x, 2, colMeans(x))))
})

test_that("the inverse and orthonormal variants are consistent", {
  set.seed(7)
  x <- sample_scenario("A1", 80, 2)
  res <- symmetry_test(x, "central", B = 200)
  expect_setequal(res$variant, c("thesis", "orthonormal", "inverse"))
  expect_true(all(res$p_value >= 0 & res$p_value <= 1))
  # the inverse form does not depend on the scaling of the basis
  set.seed(8)
  a <- symmetry_test(x, "central", basis = legendre_basis(2, 3, normalise = "standard"), B = 200)
  set.seed(8)
  b <- symmetry_test(x, "central", basis = legendre_basis(2, 3, normalise = "orthonormal"), B = 200)
  expect_equal(a$statistic[a$variant == "inverse"], b$statistic[b$variant == "inverse"])
  expect_equal(a$statistic[a$variant == "orthonormal"], b$statistic[b$variant == "thesis"])
  expect_equal(b$statistic[b$variant == "orthonormal"], b$statistic[b$variant == "thesis"])
})

test_that("both tests detect a strongly asymmetric sample", {
  set.seed(9)
  x <- sample_scenario("A4", 200, 2)
  expect_true(symmetry_test(x, "central", B = 300)$reject[1])
  expect_true(symmetry_test(x, "angular", B = 300)$reject[1])
})

test_that("level under a known symmetric null is close to 5% on a small run", {
  # 200 replications of S1 (d = 2, n = 50, B = 200): the rejection count is
  # Binomial(200, ~0.05); accept 2-20 (a 99.9% range around 10)
  set.seed(10)
  rej <- vapply(1:200, function(r) {
    x <- sample_scenario("S1", 50, 2)
    res <- symmetry_test(x, "central", B = 200, variants = "thesis")
    ang <- symmetry_test(x, "angular", B = 200, variants = "thesis")
    c(res$reject, ang$reject)
  }, logical(2))
  expect_gte(sum(rej[1, ]), 2)
  expect_lte(sum(rej[1, ]), 20)
  expect_gte(sum(rej[2, ]), 2)
  expect_lte(sum(rej[2, ]), 20)
})

test_that("the 2016 variant runs on bivariate data", {
  set.seed(11)
  x <- sample_scenario("S3", 200, 2)
  res <- code2016_test(x, "central", B = 100)
  expect_equal(res$variant, "code2016")
  expect_type(res$reject, "logical")
})

test_that("degree-1 Legendre components vanish for the central test, in data and bootstrap", {
  # sum_j z_ij = 0 after centring at the (bootstrap) mean, so the pure
  # degree-1 terms P_1(z_i) carry no information under the thesis bootstrap
  set.seed(12)
  x <- sample_scenario("A4", 60, 2)
  b <- legendre_basis(2, 3)
  lin <- rowSums(b$terms) == 1
  expect_equal(process_vector(standardise_sample(x, "central"), b)[lin], c(0, 0))
  expect_equal(process_vector(standardise_sample(symmetrise(x), "central"), b)[lin], c(0, 0))
  # with the 2016 script's sign flips (no re-centring) they do not vanish
  z <- standardise_sample(x, "central")
  flipped <- process_vector(sample(c(-1, 1), 60, replace = TRUE) * z, b)[lin]
  expect_true(all(abs(flipped) > 1e-8))
})

test_that("the vectorised bootstrap equals one process vector per symmetrised sample", {
  set.seed(13)
  x <- sample_scenario("A2", 30, 3)
  idx <- matrix(sample.int(30, 30 * 5, replace = TRUE), 30, 5)
  eps <- matrix(sample(c(-1, 1), 30 * 5, replace = TRUE), 30, 5)
  theta <- colMeans(x)
  for (type in c("central", "angular")) {
    b <- default_basis(type, 3)
    fast <- bootstrap_vectors(x, type, b, idx, eps)
    slow <- t(vapply(1:5, function(k) {
      xs <- sweep(eps[, k] * sweep(x[idx[, k], ], 2, theta), 2, theta, `+`)
      process_vector(standardise_sample(xs, type), b)
    }, numeric(n_functions(b))))
    expect_equal(unname(fast), slow)
  }
})

test_that("the 2016 variant's sign-flip bootstrap matches flipping the points", {
  set.seed(14)
  z <- standardise_sample(sample_scenario("A2", 40, 2), "central")
  b <- legendre_basis(2, 5)
  eps <- sample(c(-1, 1), 40, replace = TRUE)
  expect_equal(
    drop(crossprod(eps, antisymmetric_part(b, z))) / sqrt(40),
    process_vector(eps * z, b)
  )
})

test_that("the 2016 angular variant drops a point sitting at the median", {
  x <- rbind(c(0, 0), c(1, 2), c(-1, -1), c(2, -3), c(-2, 1))
  x <- rbind(x, matrix(stats::rnorm(40), 20) * 3 + 0.01)
  x <- rbind(x, apply(x, 2, stats::median))
  res <- code2016_test(x, "angular", B = 50)
  expect_false(is.na(res$statistic))
})
