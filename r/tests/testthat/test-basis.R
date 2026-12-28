test_that("term counts match the thesis: 6 and 40 Legendre products, 4 and 35 harmonics", {
  expect_equal(n_functions(legendre_basis(2, 3)), 6)
  expect_equal(n_functions(legendre_basis(5, 3)), 40)
  expect_equal(n_functions(harmonic_basis(2, 3)), 4)
  expect_equal(n_functions(harmonic_basis(5, 3)), 35)
  # the 2016 script's two-dimensional class: odd total degree up to 5
  expect_equal(n_functions(legendre_basis(2, 5)), 12)
})

test_that("Legendre polynomials match Table 4.1", {
  x <- seq(-1, 1, length.out = 7)
  p <- legendre_matrix(x, 5)
  expect_equal(p[, 3], (3 * x^2 - 1) / 2)
  expect_equal(p[, 4], (5 * x^3 - 3 * x) / 2)
  expect_equal(p[, 5], (35 * x^4 - 30 * x^2 + 3) / 8)
  expect_equal(p[, 6], (63 * x^5 - 70 * x^3 + 15 * x) / 8)
})

test_that("multivariate Legendre products are orthogonal on the cube", {
  # Gauss-Legendre rule with 6 nodes: exact for degree <= 11 per coordinate
  gl <- gauss_legendre(6)
  grid <- as.matrix(expand.grid(gl$x, gl$x, gl$x))
  w <- apply(expand.grid(gl$w, gl$w, gl$w), 1, prod)
  for (norm in c("standard", "orthonormal")) {
    b <- legendre_basis(3, 3, parity = "all", normalise = norm)
    f <- eval_basis(b, grid)
    gram <- crossprod(f * w, f)
    expect_equal(gram[upper.tri(gram)], rep(0, sum(upper.tri(gram))), tolerance = 1e-12)
    expected <- if (norm == "orthonormal") rep(1, nrow(b$terms)) else apply(b$terms, 1, function(a) prod(2 / (2 * a + 1)))
    expect_equal(diag(gram), expected, tolerance = 1e-12)
  }
})

test_that("spherical harmonics are orthonormal on the circle (exact quadrature)", {
  phi <- 2 * pi * (0:63) / 64
  u <- cbind(cos(phi), sin(phi))
  for (parity in c("odd", "even")) {
    f <- eval_basis(harmonic_basis(2, 4, parity), u)
    expect_equal(crossprod(f) / 64, diag(ncol(f)), tolerance = 1e-10)
  }
})

test_that("spherical harmonics are orthonormal on the 5-sphere (Monte Carlo)", {
  set.seed(1)
  u <- runif_sphere(2e5, 5)
  f <- eval_basis(harmonic_basis(5, 3), u)
  gram <- crossprod(f) / nrow(u)
  expect_lt(max(abs(gram - diag(ncol(f)))), 0.05)
})

test_that("odd harmonics in d = 2 span cos/sin of angles 1 and 3", {
  phi <- stats::runif(50, 0, 2 * pi)
  f <- eval_basis(harmonic_basis(2, 3), cbind(cos(phi), sin(phi)))
  trig <- sqrt(2) * cbind(cos(phi), sin(phi), cos(3 * phi), sin(3 * phi))
  # trig = f %*% R for an orthogonal R
  r <- qr.solve(f, trig)
  expect_equal(f %*% r, trig, tolerance = 1e-10)
  expect_equal(crossprod(r), diag(4), tolerance = 1e-10)
})

test_that("the harmonic basis has the dimension SH(d, 1) + SH(d, 3) of section 4.4", {
  sh <- function(d, j) choose(d + j - 1, j) - if (j >= 2) choose(d + j - 3, j - 2) else 0
  for (d in 2:6) {
    expect_equal(n_functions(harmonic_basis(d, 3)), sh(d, 1) + sh(d, 3))
  }
})

test_that("sphere moments are right in low dimension", {
  expect_equal(sphere_moment(c(2, 0)), 1 / 2)
  expect_equal(sphere_moment(c(2, 2)), 1 / 8)
  expect_equal(sphere_moment(c(4, 0, 0)), 1 / 5)
  expect_equal(sphere_moment(c(1, 2)), 0)
})
