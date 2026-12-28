# The simulated distributions of chapter 5. When the thesis gives a
# univariate distribution it is the distribution of each (independent)
# marginal.

sigma0 <- matrix(c(2, 1, 1, 1), 2)
sigma1 <- matrix(c(10, 3, 3, 2), 2)
# Covariance matrix of the five-dimensional normal (section 5.1; the thesis
# writes "S1" there, but the normal is S3)
sigma5 <- matrix(1, 5, 5) + diag(c(4, 3, 2, 1, 0))

#' Scenarios: name, the symmetry it has, and the dimensions it is used in.
#'
#' `S5` is the thesis's A8 under its angular-symmetry name. `S6` is not in
#' the thesis: an extension, angularly symmetric about its mean (0) but not
#' centrally symmetric (see [sample_scenario()]).
scenarios <- tibble::tribble(
  ~scenario, ~description, ~central, ~angular, ~dims,
  "S1", "Unif(-1, 1) marginals", TRUE, TRUE, "2,5",
  "S2", "Beta(2, 2) marginals", TRUE, TRUE, "2,5",
  "S3", "N(0, Sigma)", TRUE, TRUE, "2,5",
  "S4", "50-50 mixture N(+-(10, 10), Sigma1)", TRUE, TRUE, "2",
  "A1", "Weibull(shape 1, scale 1) marginals", FALSE, FALSE, "2,5",
  "A2", "Weibull(shape 2, scale 1) marginals", FALSE, FALSE, "2,5",
  "A3", "Weibull(shape 2.5, scale 1) marginals", FALSE, FALSE, "2,5",
  "A4", "Exp(1) marginals", FALSE, FALSE, "2,5",
  "A5", "chi-square(10) marginals", FALSE, FALSE, "2,5",
  "A6", "40-60 mixture N((10, 10), Sigma0), N((-10, -10), Sigma0)", FALSE, FALSE, "2",
  "A7", "40-60 mixture N((1, 1), Sigma0), N((-1, -1), Sigma0)", FALSE, FALSE, "2",
  "A8", "U uniform on the sphere, X = (U . e1) U", NA, NA, "2,5",
  "S6", "X = R (1 + c h3(U)) U, R ~ Unif(0.5, 1.5)", FALSE, TRUE, "2,5"
)

#' Draw a sample from a scenario.
#'
#' @param scenario name from [scenarios] ("S5" is accepted for "A8")
#' @param n sample size
#' @param d dimension (2 or 5; S4, A6 and A7 only exist for d = 2)
#' @return numeric matrix n x d
sample_scenario <- function(scenario, n, d) {
  if (scenario == "S5") scenario <- "A8"
  iid <- function(r) matrix(r(n * d), n, d)
  switch(scenario,
    S1 = iid(function(m) stats::runif(m, -1, 1)),
    S2 = iid(function(m) stats::rbeta(m, 2, 2)),
    S3 = rmvnorm(n, rep(0, d), if (d == 2) sigma0 else if (d == 5) sigma5 else stop("S3 is defined for d = 2 or 5")),
    S4 = mixture(n, d, 0.5, c(10, 10), c(-10, -10), sigma1),
    A1 = iid(function(m) stats::rweibull(m, shape = 1, scale = 1)),
    A2 = iid(function(m) stats::rweibull(m, shape = 2, scale = 1)),
    A3 = iid(function(m) stats::rweibull(m, shape = 2.5, scale = 1)),
    A4 = iid(function(m) stats::rexp(m, 1)),
    A5 = iid(function(m) stats::rchisq(m, 10)),
    A6 = mixture(n, d, 0.4, c(10, 10), c(-10, -10), sigma0),
    A7 = mixture(n, d, 0.4, c(1, 1), c(-1, -1), sigma0),
    A8 = {
      u <- runif_sphere(n, d)
      u[, 1] * u
    },
    S6 = {
      u <- runif_sphere(n, d)
      stats::runif(n, 0.5, 1.5) * s6_radius(u) * u
    },
    stop("unknown scenario ", scenario)
  )
}

#' Radius profile of S6: 1 + c h3(u), with h3(u) = u_1^3 - 3 u_1 / (d + 2)
#' (a degree-3 spherical harmonic, so E[h3(U) U] = 0 and the mean is 0) and
#' c chosen so that the radius ranges over [0.1, 1.9].
s6_radius <- function(u) {
  d <- ncol(u)
  h3 <- u[, 1]^3 - 3 * u[, 1] / (d + 2)
  1 + 0.9 * h3 / ((d - 1) / (d + 2))
}

#' Points uniform on the unit sphere of R^d.
runif_sphere <- function(n, d) {
  z <- matrix(stats::rnorm(n * d), n, d)
  z / sqrt(rowSums(z^2))
}

#' Multivariate normal sample (Cholesky factor of sigma).
rmvnorm <- function(n, mu, sigma) {
  z <- matrix(stats::rnorm(n * length(mu)), n) %*% chol(sigma)
  sweep(z, 2, mu, `+`)
}

#' Two-component normal mixture with common covariance; d must be 2.
mixture <- function(n, d, p1, mu1, mu2, sigma) {
  if (d != 2) stop("the mixture scenarios are defined for d = 2 only")
  first <- stats::runif(n) < p1
  x <- rmvnorm(n, c(0, 0), sigma)
  x + outer(first, mu1) + outer(!first, mu2)
}
