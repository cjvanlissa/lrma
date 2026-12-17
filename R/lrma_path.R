lrma_path <- function(x, y, vi, lambda, standardize = TRUE,
                      intercept = TRUE, tau2_start = NULL,
                      beta_start = NULL, control = list(),
                      fitted = FALSE, .allow_constant = FALSE) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  y <- as.numeric(y)
  vi <- as.numeric(vi)
  n <- length(y)
  p <- ncol(x)
  if (n < 2L) stop("Sample size is smaller than 2; cannot run lrma().")
  if (p < 1L) stop("No moderators; cannot run lrma().")
  if (nrow(x) != n || length(vi) != n) stop("Discrepancy between the length of y, vi, and nrow(x).")
  if (any(!is.finite(x)) || any(!is.finite(y)) ||
      any(!is.finite(vi)) || any(vi <= 0))
    stop("Invalid data or sampling variances.")
  if (!is.numeric(lambda) || !length(lambda) ||
      any(!is.finite(lambda)) || any(lambda < 0))
    stop("lambda must be a nonempty vector of finite, nonnegative values.")
  if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(p))
  nm <- colnames(x)
  center <- setNames(rep(0, p), nm)
  scale <- setNames(rep(1, p), nm)
  constant <- apply(x, 2L, function(z) all(z == z[1L]))
  if (!.allow_constant && any(constant))
    stop("Moderators must have nonzero variance.")
  if (standardize) {
    center <- colMeans(x)
    scale <- apply(x, 2L, sd)
    scale[constant] <- 1
    if (any(!is.finite(scale)) || any(scale <= 0))
      stop("Moderators must have nonzero variance.")
    xs <- sweep(sweep(x, 2L, center, "-"), 2L, scale, "/")
    if (intercept && any(constant)) xs[, constant] <- 0
  } else xs <- x
  X <- if (intercept) cbind("(Intercept)" = 1, xs) else xs
  q <- ncol(X)
  defaults <- list(maxit = 200L, tol = 1e-7, cd.maxit = 10000L,
                   cd.tol = 1e-8, tau2.upper = NULL, tau.grid = 128L)
  ctrl <- modifyList(defaults, control)
  if (is.null(tau2_start)) tau2_start <- max(0, var(y) - mean(vi))
  if (is.null(beta_start)) beta_start <- numeric(q)
  if (length(beta_start) != q || any(!is.finite(beta_start)))
    stop("beta_start must have one finite value per design-matrix column.")
  if (length(tau2_start) != 1L || !is.finite(tau2_start) || tau2_start < 0)
    stop("Invalid tau2_start.")
  upper <- ctrl$tau2.upper
  if (is.null(upper)) upper <- max(var(y), mean(vi), tau2_start, 1e-4) * 100
  if (length(upper) != 1L || !is.finite(upper) || upper <= 0 || tau2_start > upper)
    stop("Invalid tau2.upper.")
  ord <- order(lambda, decreasing = TRUE)
  fit <- lrma_path_cpp(X, y, vi, lambda[ord], as.numeric(beta_start),
                       as.numeric(tau2_start), isTRUE(intercept),
                       as.integer(ctrl$maxit), as.numeric(ctrl$tol),
                       as.integer(ctrl$cd.maxit), as.numeric(ctrl$cd.tol),
                       as.numeric(upper), as.integer(ctrl$tau.grid))
  inv <- order(ord)
  B <- fit$coef_std[, inv, drop = FALSE]
  rownames(B) <- colnames(X)
  colnames(B) <- paste0("lambda_", seq_along(lambda))
  if (standardize) {
    if (intercept) {
      b <- sweep(B[-1L, , drop = FALSE], 1L, scale, "/")
      b0 <- B[1L, ] - colSums(sweep(b, 1L, center, "*"))
      B_original <- rbind("(Intercept)" = b0, b)
    } else B_original <- sweep(B, 1L, scale, "/")
  } else B_original <- B
  rownames(B_original) <- colnames(X)
  out <- list(coef = B_original, coef_std = B, tau2 = fit$tau2[inv],
              lambda = lambda, objective = fit$objective[inv],
              convergence = as.integer(!fit$converged[inv]),
              cd.converged = fit$cd_converged[inv],
              iterations = fit$iterations[inv],
              cd.iterations = fit$cd_iterations[inv],
              kkt.scans = fit$kkt_scans[inv],
              kkt.violation = fit$kkt_violation[inv],
              active.size = fit$active_size[inv],
              center = center, scale = scale, intercept = intercept,
              standardize = standardize, call = match.call())
  if (fitted) {
    X_original <- if (intercept) cbind(1, x) else x
    out$fitted_values <- unname(X_original %*% B_original)
    out$residuals <- sweep(out$fitted_values, 1L, y, function(f, yi) yi - f)
  }
  class(out) <- "lrma_path"
  out
}
