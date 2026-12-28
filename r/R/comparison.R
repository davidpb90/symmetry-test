# Established tests run on the same samples, for comparison (thesis,
# section 6.2, lists such a comparison as future work).
#
# Central symmetry: Henze, Klar and Meintanis (2003), the affine-invariant
# test based on the imaginary part of the empirical characteristic function
# of the scaled residuals, calibrated by its sign-change permutation
# procedure.
#
# Angular symmetry: Dutta, Ghosh and Chaudhuri (2011), the depth of the
# half-space (Tukey) median, which equals 1/2 exactly when the distribution
# is angularly symmetric, calibrated by sign changes about the median.

#' Henze-Klar-Meintanis test of central symmetry about an unknown point.
#'
#' T_{n,a} = pi^{d/2} / (2 n a^{d/2}) sum_{i,j} [exp(-|Y_i - Y_j|^2 / (4a)) -
#' exp(-|Y_i + Y_j|^2 / (4a))], with Y_j = S_n^{-1/2} (X_j - mean) and S_n
#' the covariance matrix with divisor n. Critical values come from the
#' permutation statistic T^P_{n,a} (sign changes U_j of the residuals, with
#' the correction for the estimated centre), as written out in Henze and
#' Mayer (2018), section 2. Everything depends on the data only through the
#' Gram matrix G_ij = Y_i' Y_j.
#'
#' @param x numeric matrix n x d
#' @param a weight parameter of exp(-a |t|^2)
#' @param B number of sign-change samples
#' @param alpha level
#' @return one-row tibble
hkm_test <- function(x, a = 1, B = 1000, alpha = 0.05) {
  x <- as.matrix(x)
  n <- nrow(x)
  d <- ncol(x)
  y <- sweep(x, 2, colMeans(x))
  s <- crossprod(y) / n
  g <- y %*% solve(s, t(y))
  gd <- diag(g)
  ss <- outer(gd, gd, `+`)
  const <- pi^(d / 2) / (2 * n * a^(d / 2))
  t_obs <- const * sum(exp(-(ss - 2 * g) / (4 * a)) - exp(-(ss + 2 * g) / (4 * a)))
  t_perm <- vapply(seq_len(B), function(b) {
    u <- sample(c(-1, 1), n, replace = TRUE)
    gu <- g * outer(u, u) # Z_i' Z_j
    zz <- u * drop(g %*% u) / n # Z_i' Zbar
    zbar2 <- sum(zz) / n # |Zbar|^2
    dm <- ss - 2 * gu
    dp <- ss + 2 * gu
    cm <- outer(zz, zz, `-`)
    cp <- outer(zz, zz, `+`)
    const * sum(
      (2 + zbar2 / (2 * a) - (1 + cm / (2 * a))^2) * exp(-dm / (4 * a)) +
        (zbar2 / (2 * a) - (1 + cp / (2 * a))^2) * exp(-dp / (4 * a))
    )
  }, numeric(1))
  crit <- unname(stats::quantile(t_perm, 1 - alpha))
  tibble::tibble(
    variant = "hkm", statistic = t_obs, critical = crit,
    reject = t_obs > crit, p_value = mean(t_perm >= t_obs)
  )
}

#' Dutta-Ghosh-Chaudhuri test of angular symmetry.
#'
#' Statistic: Delta_n, the half-space depth of the half-space median.
#' Reference samples: x*_i = m + z_i (x_i - m) with m the half-space median
#' and z_i Rademacher signs. H0 is rejected when the share of reference
#' depths at or below Delta_n is under alpha (Dutta et al., 2011, section 3).
#' The median and its depth come from mrfDepth::hdepthmedian: exact for
#' d = 2, approximated with random directions for d > 2.
#'
#' @param x numeric matrix n x d
#' @param B number of reference samples
#' @param alpha level
#' @return one-row tibble
dgc_test <- function(x, B = 1000, alpha = 0.05) {
  x <- as.matrix(x)
  med <- mrfDepth::hdepthmedian(x)
  m <- drop(med$median)
  y <- sweep(x, 2, m)
  ref <- vapply(seq_len(B), function(b) {
    xs <- sweep(sample(c(-1, 1), nrow(x), replace = TRUE) * y, 2, m, `+`)
    mrfDepth::hdepthmedian(xs)$depth
  }, numeric(1))
  p <- mean(ref <= med$depth)
  tibble::tibble(
    variant = "dgc", statistic = med$depth, critical = NA_real_,
    reject = p < alpha, p_value = p
  )
}
