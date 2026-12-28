# Gauss-Legendre nodes and weights on [-1, 1] (Golub-Welsch).
gauss_legendre <- function(m) {
  j <- seq_len(m - 1)
  beta <- j / sqrt(4 * j^2 - 1)
  jac <- matrix(0, m, m)
  jac[cbind(j, j + 1)] <- beta
  jac[cbind(j + 1, j)] <- beta
  e <- eigen(jac, symmetric = TRUE)
  list(x = e$values, w = 2 * e$vectors[1, ]^2)
}
