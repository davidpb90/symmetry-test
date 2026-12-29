# The bootstrap tests for central and angular symmetry (thesis, chapter 4).
#
# For a sample X_1, ..., X_n with mean theta_n, the process is
#   xi_n(f) = n^{-1/2} sum_j [ f(Z_j) - f(-Z_j) ],
# with Z_j = (X_j - theta_n) scaled coordinate-wise into [-1, 1]^d (central
# symmetry, Legendre products) or projected onto the unit sphere (angular
# symmetry, spherical harmonics). nu_n is the vector of xi_n(f) over the
# class F_k. Bootstrap samples come from the symmetrised empirical measure
# P_n^S: resample with replacement, multiply the centred points by
# Rademacher signs and add theta_n back. The statistic is
#   Q_n = nu_n' C nu_n,
# with C the covariance matrix of the bootstrap vectors nu_{n,j}, and H0 is
# rejected when Q_n exceeds the 1 - alpha quantile of Q_{n,j} = nu_{n,j}' C
# nu_{n,j}.

#' Map a sample to the points at which the test functions are evaluated.
#'
#' @param x numeric matrix n x d
#' @param type "central": centre at the mean and divide each coordinate by
#'   its maximum absolute value, so the points lie in [-1, 1]^d (section
#'   4.2); "angular": centre at the mean and project onto the unit sphere
#'   (section 4.4)
#' @return matrix n x d
standardise_sample <- function(x, type = c("central", "angular")) {
  type <- match.arg(type)
  y <- sweep(x, 2, colMeans(x))
  if (type == "central") {
    sweep(y, 2, apply(abs(y), 2, max), `/`)
  } else {
    y / sqrt(rowSums(y^2))
  }
}

#' The vector nu_n: the process xi_n evaluated at every function of a basis.
#'
#' @param z standardised points (see [standardise_sample()])
#' @param basis a basis from [legendre_basis()] or [harmonic_basis()]
#' @return numeric vector, one entry per basis function
process_vector <- function(z, basis) {
  colSums(antisymmetric_part(basis, z)) / sqrt(nrow(z))
}

#' f(z) - f(-z) for every function f of the basis. When every function is
#' odd (all terms of odd total degree) this is 2 f(z), which saves one
#' evaluation of the basis.
antisymmetric_part <- function(basis, z) {
  if (all(rowSums(basis$terms) %% 2 == 1)) {
    2 * eval_basis(basis, z)
  } else {
    eval_basis(basis, z) - eval_basis(basis, -z)
  }
}

#' A sample from the symmetrised empirical measure P_n^S (section 4.2).
#'
#' @param x numeric matrix n x d
#' @param resample draw the points with replacement from the sample (the
#'   thesis); FALSE only flips signs of the observed points
#' @return matrix n x d
symmetrise <- function(x, resample = TRUE) {
  n <- nrow(x)
  theta <- colMeans(x)
  idx <- if (resample) sample.int(n, n, replace = TRUE) else seq_len(n)
  eps <- sample(c(-1, 1), n, replace = TRUE)
  y <- sweep(x[idx, , drop = FALSE], 2, theta)
  sweep(eps * y, 2, theta, `+`)
}

#' Bootstrap test of central or angular symmetry.
#'
#' @param x numeric matrix n x d
#' @param type "central" or "angular"
#' @param basis test functions; by default Legendre products of odd total
#'   degree up to 3 (central) or spherical harmonics of odd degree up to 3
#'   (angular), as in chapter 5
#' @param B number of bootstrap samples
#' @param alpha level
#' @param variants which weightings of the quadratic form to report:
#'   "thesis" (Q = nu' C nu with the basis as given, the statistic of section
#'   4.2), "orthonormal" (the same with Legendre polynomials scaled to unit
#'   L2 norm; central test only) and "inverse" (Q = nu' C^+ nu, a
#'   Mahalanobis-type form that does not depend on how the basis is
#'   scaled). All variants use the same bootstrap samples.
#' @return tibble with one row per variant: statistic, critical value,
#'   rejection and bootstrap p-value
symmetry_test <- function(x, type = c("central", "angular"), basis = NULL,
                          B = 1000, alpha = 0.05,
                          variants = c("thesis", "orthonormal", "inverse")) {
  type <- match.arg(type)
  x <- as.matrix(x)
  d <- ncol(x)
  if (is.null(basis)) basis <- default_basis(type, d)
  if (!inherits(basis, "legendre_basis")) variants <- setdiff(variants, "orthonormal")
  nu <- process_vector(standardise_sample(x, type), basis)
  n <- nrow(x)
  idx <- matrix(sample.int(n, n * B, replace = TRUE), n, B)
  eps <- matrix(sample(c(-1, 1), n * B, replace = TRUE), n, B)
  boot <- bootstrap_vectors(x, type, basis, idx, eps)
  quadratic_decisions(nu, boot, alpha, variants, basis)
}

#' Process vectors of many symmetrised samples at once.
#'
#' Column b of `idx` and `eps` defines bootstrap sample b: the points
#' theta_n + eps[, b] * (x[idx[, b], ] - theta_n), which are then
#' standardised with their own mean (and scale) as in
#' [standardise_sample()]. Equivalent to calling [process_vector()] on each
#' sample in turn, but evaluates the basis once on all B * n points.
#'
#' @param idx integer matrix n x B of resampled row indices
#' @param eps matrix n x B of Rademacher signs
#' @return matrix B x k
bootstrap_vectors <- function(x, type, basis, idx, eps) {
  n <- nrow(idx)
  B <- ncol(idx)
  theta <- colMeans(x)
  ys <- lapply(seq_len(ncol(x)), function(j) {
    v <- eps * (matrix(x[idx, j], n, B) - theta[j])
    sweep(v, 2, colMeans(v)) # centre at the bootstrap mean
  })
  if (type == "central") {
    zs <- lapply(ys, function(v) sweep(v, 2, apply(abs(v), 2, max), `/`))
  } else {
    r <- sqrt(Reduce(`+`, lapply(ys, function(v) v^2)))
    zs <- lapply(ys, function(v) v / r)
  }
  z <- vapply(zs, as.vector, numeric(n * B))
  if (!is.matrix(z)) z <- matrix(z, ncol = ncol(x))
  f <- antisymmetric_part(basis, z)
  rowsum(f, rep(seq_len(B), each = n), reorder = FALSE) / sqrt(n)
}

#' Default class of test functions used in chapter 5.
default_basis <- function(type, d) {
  if (type == "central") legendre_basis(d, 3) else harmonic_basis(d, 3)
}

#' Decisions of the quadratic-form test for several weight matrices.
#'
#' @param nu observed vector
#' @param boot matrix B x k of bootstrap vectors
#' @inheritParams symmetry_test
quadratic_decisions <- function(nu, boot, alpha, variants, basis) {
  cv <- stats::cov(boot)
  weights <- list(
    thesis = cv,
    orthonormal = if ("orthonormal" %in% variants) {
      s <- orthonormal_scale(basis)
      (s^2) * t(t(cv) * s^2)
    },
    inverse = if ("inverse" %in% variants) pseudo_inverse(cv)
  )
  purrr::map(variants, function(v) {
    w <- weights[[v]]
    q <- drop(t(nu) %*% w %*% nu)
    qb <- rowSums((boot %*% w) * boot)
    crit <- unname(stats::quantile(qb, 1 - alpha))
    tibble::tibble(
      variant = v, statistic = q, critical = crit,
      reject = q > crit, p_value = mean(qb >= q)
    )
  }) |>
    purrr::list_rbind()
}

#' Factor that turns each standard multivariate Legendre product into an
#' orthonormal one: prod_i sqrt((2 a_i + 1) / 2).
orthonormal_scale <- function(basis) {
  if (identical(basis$normalise, "orthonormal")) {
    return(rep(1, nrow(basis$terms)))
  }
  apply(basis$terms, 1, function(a) prod(sqrt((2 * a + 1) / 2)))
}

#' Moore-Penrose pseudo-inverse of a symmetric matrix.
pseudo_inverse <- function(m, tol = 1e-10) {
  e <- eigen(m, symmetric = TRUE)
  keep <- e$values > tol * max(e$values)
  e$vectors[, keep, drop = FALSE] %*%
    (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
}

#' The bivariate test as the 2016 script `ReflectionSymmetry.R` runs it.
#'
#' Reproduces the steps of the script's simulation loop (lines 219-338 of
#' the file) for d = 2, to see how far its choices move the results: trim
#' the points outside the 5%-95% range of either coordinate; centre at the
#' mean (central) or the coordinate-wise median (angular); scale each
#' coordinate by its maximum absolute value (central) or project onto the
#' circle (angular; a point that coincides with the median, whose direction
#' the script would compute as 0/0, is dropped); use the script's two-dimensional class, Legendre
#' products of odd total degree up to 5, for both tests; bootstrap by
#' flipping the signs of the standardised points, without resampling or
#' re-centring; reject when Q_n is at least the 95% bootstrap quantile.
#'
#' @param x numeric matrix n x 2
#' @param type "central" or "angular"
#' @param B number of bootstrap samples
#' @return one-row tibble
code2016_test <- function(x, type = c("central", "angular"), B = 1000, alpha = 0.05) {
  type <- match.arg(type)
  stopifnot(ncol(x) == 2)
  q <- apply(x, 2, stats::quantile, probs = c(0.05, 0.95))
  keep <- x[, 1] > q[1, 1] & x[, 1] < q[2, 1] & x[, 2] > q[1, 2] & x[, 2] < q[2, 2]
  x <- x[keep, , drop = FALSE]
  if (type == "central") {
    y <- sweep(x, 2, colMeans(x))
    z <- sweep(y, 2, apply(abs(y), 2, max), `/`)
  } else {
    y <- sweep(x, 2, apply(x, 2, stats::median))
    # with an odd number of points a data point can be the median in both
    # coordinates; its direction is 0/0 (NaN in the script), so drop it
    r <- sqrt(rowSums(y^2))
    z <- y[r > 0, , drop = FALSE] / r[r > 0]
  }
  basis <- legendre_basis(2, 5)
  nu <- process_vector(z, basis)
  # the class is odd, so flipping point i by eps_i flips its contribution:
  # each bootstrap vector is eps' (f(z_i) - f(-z_i))_i / sqrt(n)
  eps <- matrix(sample(c(-1, 1), nrow(z) * B, replace = TRUE), nrow(z), B)
  boot <- crossprod(eps, antisymmetric_part(basis, z)) / sqrt(nrow(z))
  cv <- stats::cov(boot)
  qn <- drop(t(nu) %*% cv %*% nu)
  qb <- rowSums((boot %*% cv) * boot)
  crit <- unname(stats::quantile(qb, 1 - alpha))
  tibble::tibble(
    variant = "code2016", statistic = qn, critical = crit,
    reject = qn >= crit, p_value = mean(qb >= qn)
  )
}
