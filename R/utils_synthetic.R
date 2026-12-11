# ==============================================================================
# utils_synthetic.R
# Gaussian-copula simulator used to build the synthetic dataset.
#
# Each variable is described only by aggregate parameters:
#   - numeric:     a smoothed quantile curve (percentiles 1-99) and rounding digits
#   - categorical: level labels and their proportions
#   - discrete:    ordered numeric values and their proportions
# Dependence between variables is described by a latent (normal-scale)
# correlation matrix. No individual record is stored anywhere in this file.
# ==============================================================================

# `exact`: names of categorical variables whose proportions should be met as
# closely as possible (e.g. a randomised allocation), assigned by latent rank.
simulate_copula <- function(spec, n, seed = 2026, exact = character()) {
  set.seed(seed)
  vars <- names(spec$margins)
  R <- spec$corr[vars, vars]
  # Make sure the matrix is positive definite before sampling
  ev <- eigen(R, symmetric = TRUE)
  if (min(ev$values) < 1e-6) {
    ev$values <- pmax(ev$values, 1e-6)
    R <- ev$vectors %*% diag(ev$values) %*% t(ev$vectors)
    R <- stats::cov2cor(R)
  }
  z <- matrix(stats::rnorm(n * length(vars)), n) %*% chol(R)
  u <- stats::pnorm(z)
  out <- vector("list", length(vars))
  names(out) <- vars
  for (j in seq_along(vars)) {
    m <- spec$margins[[vars[j]]]
    if (m$type == "numeric") {
      x <- stats::approx(m$p, m$q, xout = u[, j], rule = 2, ties = "ordered")$y
      out[[j]] <- round(x, m$digits)
    } else {
      cuts <- c(0, cumsum(m$prob))
      cuts[length(cuts)] <- 1
      uj <- if (vars[j] %in% exact) (rank(u[, j], ties.method = "first") - 0.5) / n else u[, j]
      idx <- findInterval(uj, cuts, rightmost.closed = TRUE, all.inside = TRUE)
      out[[j]] <- m$levels[idx]
      if (identical(m$type, "discrete")) out[[j]] <- as.numeric(out[[j]])
    }
  }
  as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}
