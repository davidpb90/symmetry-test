# Test-function classes (thesis, sections 4.2 and 4.4): products of Legendre
# polynomials on the cube [-1, 1]^d for central symmetry, and spherical
# harmonics on the unit sphere for angular symmetry. Everything is evaluated
# in vectorised form on an n x d matrix of points.

#' Exponent vectors of all d-variate terms with total degree at most `k`.
#'
#' @param d dimension
#' @param k maximum total degree
#' @param parity "odd", "even" or "all": which total degrees to keep. Odd
#'   total degree is what the tests use: every even function f has
#'   f(z) - f(-z) = 0, so it contributes nothing to the process.
#' @return integer matrix, one row per term, one column per coordinate,
#'   ordered by total degree and then lexicographically
degree_terms <- function(d, k, parity = c("odd", "even", "all")) {
  parity <- match.arg(parity)
  grid <- as.matrix(expand.grid(rep(list(0:k), d)))
  deg <- rowSums(grid)
  keep <- deg <= k & switch(parity,
    odd = deg %% 2 == 1,
    even = deg %% 2 == 0,
    all = TRUE
  )
  grid <- grid[keep, , drop = FALSE]
  deg <- rowSums(grid)
  ord <- do.call(order, c(list(deg), rev(lapply(seq_len(d), function(j) -grid[, j]))))
  out <- grid[ord, , drop = FALSE]
  dimnames(out) <- NULL
  storage.mode(out) <- "integer"
  out
}

#' Legendre polynomials P_0, ..., P_k evaluated at x.
#'
#' Uses the three-term recurrence (j + 1) P_{j+1} = (2j + 1) x P_j - j P_{j-1},
#' which gives the polynomials of Table 4.1 of the thesis (P_j(1) = 1).
#'
#' @param x numeric vector
#' @param k maximum order
#' @param normalise "standard" (Table 4.1) or "orthonormal" (multiplied by
#'   sqrt((2j + 1) / 2), so that the integral of P_j^2 over [-1, 1] is 1)
#' @return matrix length(x) x (k + 1); column j + 1 holds P_j
legendre_matrix <- function(x, k, normalise = c("standard", "orthonormal")) {
  normalise <- match.arg(normalise)
  p <- matrix(0, length(x), k + 1)
  p[, 1] <- 1
  if (k >= 1) p[, 2] <- x
  if (k >= 2) {
    for (j in 1:(k - 1)) {
      p[, j + 2] <- ((2 * j + 1) * x * p[, j + 1] - j * p[, j]) / (j + 1)
    }
  }
  if (normalise == "orthonormal") {
    p <- sweep(p, 2, sqrt((2 * (0:k) + 1) / 2), `*`)
  }
  p
}

#' Multivariate Legendre basis P_{a_1}(z_1) ... P_{a_d}(z_d).
#'
#' @param d dimension
#' @param k maximum total degree (the thesis uses 3)
#' @param parity see [degree_terms()]
#' @param normalise see [legendre_matrix()]
#' @return a list of class "legendre_basis" with the exponent matrix `terms`
legendre_basis <- function(d, k = 3, parity = "odd", normalise = "standard") {
  structure(
    list(d = d, k = k, terms = degree_terms(d, k, parity), normalise = normalise),
    class = "legendre_basis"
  )
}

#' Spherical-harmonic basis on the unit sphere of R^d.
#'
#' On the sphere, the restrictions of the polynomials of degree at most k
#' with odd (even) total degree span exactly the harmonics of odd (even)
#' degree at most k. The basis is therefore built from the monomials of that
#' parity, orthonormalised with respect to the uniform probability measure
#' on the sphere using the exact moments of that measure
#' ([sphere_moment()]). Linear dependencies on the sphere (such as
#' x_1 (x_1^2 + ... + x_d^2) = x_1) are removed by keeping the eigenvectors
#' of the Gram matrix with positive eigenvalues, so the number of functions
#' equals the dimension of the harmonic space: for odd degrees up to 3 that
#' is 4 in d = 2 and 35 in d = 5, the counts in section 5.2 of the thesis.
#'
#' Any orthonormal basis of the same space gives the same statistic Q_n,
#' because Q_n = nu' C nu is unchanged when nu and its bootstrap copies are
#' rotated by the same orthogonal matrix.
#'
#' @param d dimension
#' @param k maximum degree (the thesis uses 3)
#' @param parity see [degree_terms()]
#' @return a list of class "harmonic_basis": monomial exponents `terms` and
#'   the coefficient matrix `coef` (monomials x functions)
harmonic_basis <- function(d, k = 3, parity = "odd") {
  terms <- degree_terms(d, k, parity)
  m <- nrow(terms)
  gram <- matrix(0, m, m)
  for (i in seq_len(m)) {
    for (j in i:m) {
      gram[i, j] <- gram[j, i] <- sphere_moment(terms[i, ] + terms[j, ])
    }
  }
  e <- eigen(gram, symmetric = TRUE)
  keep <- e$values > 1e-10 * max(e$values)
  coef <- e$vectors[, keep, drop = FALSE] %*% diag(1 / sqrt(e$values[keep]), sum(keep))
  structure(list(d = d, k = k, terms = terms, coef = coef), class = "harmonic_basis")
}

#' E[u_1^a_1 ... u_d^a_d] for u uniform on the unit sphere of R^d.
#'
#' Zero unless every exponent is even; otherwise
#' Gamma(d/2) / Gamma((|a| + d)/2) * prod Gamma((a_i + 1)/2) / Gamma(1/2).
#'
#' @param a vector of non-negative integer exponents
sphere_moment <- function(a) {
  if (any(a %% 2 == 1)) {
    return(0)
  }
  d <- length(a)
  exp(lgamma(d / 2) - lgamma((sum(a) + d) / 2) +
    sum(lgamma((a + 1) / 2) - lgamma(1 / 2)))
}

#' Evaluate a basis at the rows of `z`.
#'
#' @param basis a "legendre_basis" or "harmonic_basis"
#' @param z numeric matrix n x d (for harmonics, points on the unit sphere)
#' @return matrix n x (number of functions)
eval_basis <- function(basis, z) UseMethod("eval_basis")

#' @export
eval_basis.legendre_basis <- function(basis, z) {
  z <- as.matrix(z)
  stopifnot(ncol(z) == basis$d)
  out <- matrix(1, nrow(z), nrow(basis$terms))
  for (j in seq_len(basis$d)) {
    p <- legendre_matrix(z[, j], basis$k, basis$normalise)
    out <- out * p[, basis$terms[, j] + 1, drop = FALSE]
  }
  out
}

#' @export
eval_basis.harmonic_basis <- function(basis, z) {
  monomials(as.matrix(z), basis$terms) %*% basis$coef
}

#' Monomials z^a for every row a of `terms`.
monomials <- function(z, terms) {
  stopifnot(ncol(z) == ncol(terms))
  out <- matrix(1, nrow(z), nrow(terms))
  for (j in seq_len(ncol(z))) {
    pw <- outer(z[, j], 0:max(terms[, j]), `^`)
    out <- out * pw[, terms[, j] + 1, drop = FALSE]
  }
  out
}

#' Number of functions in a basis.
n_functions <- function(basis) {
  if (inherits(basis, "harmonic_basis")) ncol(basis$coef) else nrow(basis$terms)
}
