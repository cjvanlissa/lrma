#' LASSO-Regularized Meta-Regression
#'
#' Fits a mixed-effects meta-regression model using Least Absolute Shrinkage
#' and Selection (LASSO) regularization of the moderator coefficients.
#' The penalty, consisting of the L1 norm of coefficient, shrinks moderator
#' effects towards zero, thereby performing moderator selection.
#' @param vi Either a numeric vector of known sampling variances, or, for
#' the formula method, a character string identifying the
#' sampling-variance variable in `data`. Sampling variances
#' must be strictly positive.
#' @param standardize Logical. If `TRUE` (default), moderator
#' variables are standardized before fitting. The intercept
#' is never standardized or penalized.
#' @param lambda A single nonnegative numeric value specifying the
#' strength of LASSO regularization. A value of zero corresponds
#' to an unpenalized model. Use [cv.lrma()] to select `lambda`
#' by cross-validation.
#' @param ... Additional arguments passed on to other functions.
#' @references
#' Tibshirani, R. (1996). Regression shrinkage and selection
#' via the lasso. Journal of the Royal Statistical Society:
#' Series B, 58(1), 267-288. \doi{10.1111/j.2517-6161.1996.tb02080.x}
#'
#' Friedman, J. H., Hastie, T., & Tibshirani, R. (2010). Regularization Paths
#' for Generalized Linear Models via Coordinate Descent. Journal of Statistical
#' Software, 33(1), 1–22. \doi{10.18637/jss.v033.i01}
#' @export
#' @examples
#' data("curry")
#' df <- curry[, c("d", "vi", "sex", "age", "donorcode")]
#' res <- lrma(d~., data = df, iter = 10)
lrma <- function(x,
                 vi = "vi",
                 standardize = TRUE,
                 lambda,
                 ...) {
  UseMethod("lrma")
}

#' @method lrma formula
#' @param formula A two-sided formula specifying the effect-size
#' outcome and moderator variables, for example
#' `yi ~ age + dose + duration`. An intercept is included by default and can be
#' omitted using `0` or `-1` in the formula, e.g.: `yi ~ 0 + age + dose`.
#' @param data A data frame containing the variables specified in `formula`.
#' @export
#' @rdname lrma
lrma.formula <- function(formula,
                         data,
                         vi = "vi",
                         standardize = TRUE,
                         lambda,
                         ...){

  if (missing(data)) {
    stop("'data' must be supplied.")
  }
  ## Sampling variances can be specified by column name
  if (is.character(vi) && length(vi) == 1L) {
    if (!vi %in% names(data)) {
      stop("Column '", vi, "' not found in 'data'.")
    }
    vi_vec <- data[[vi]]
    data[[vi]] <- NULL

  } else {
    vi_vec <- vi
  }

  ## Construct model frame for outcome + moderators
  mf <- model.frame(
    formula = formula,
    data = data,
    na.action = na.pass
  )

  y <- model.response(mf)

  ## Construct design matrix from formula
  X <- model.matrix(formula, data = mf)

  ## Determine whether formula contains an intercept
  intercept <- attr(terms(formula, data = mf), "intercept") == 1L

  ## Remove model.matrix intercept because the default method
  ## handles the intercept separately.
  if (intercept && "(Intercept)" %in% colnames(X)) {
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  }

  ## Complete-case filtering across yi, vi, and moderators
  keep <- complete.cases(y, vi_vec, X)

  if (!all(keep)) {
    warning(sum(!keep), " observation(s) removed due to missing values.")
  }

  fit <- lrma.default(
    x = X[keep, , drop = FALSE],
    y = y[keep],
    vi = vi_vec[keep],
    standardize = standardize,
    intercept = intercept,
    lambda = lambda,
    ...
  )

  fit$call <- match.call()
  fit$formula <- formula
  fit$na.action <- which(!keep)
  return(fit)
}


#' @param x An k x m numeric matrix, where k is the number of effect sizes and m
#' is the number of moderators.
#' @param y A numeric vector of k effect sizes.
#' @param intercept Logical. Whether to include an intercept in the model.
#' Defaults to `TRUE`. The intercept is never penalized.
#' @param tau2_start Starting value for `tau2`.  By default, a moment-based
#' starting value is used by computing the effect size variance minus the mean
#' sampling variance, with a minimum value of `1e-8`.
#' @param beta_start Vector of starting values for `coefficients`, including the
#' intercept when present. Defaults to the random effects-weighted regression
#' coefficients based on `tau2_start`.
#' @param control A list of settings for numerical optimization:
#'
#'   \describe{
#'     \item{maxit}{Maximum number of outer loop iterations (the loop that
#'       alternates between estimating the fixed-effect coefficients and the
#'       residual heterogeneity. Default is `200`.}
#'     \item{tol}{Convergence tolerance for the outer optimization loop. If
#'       the change in coefficients and residual heterogeneity is smaller than
#'       this value, assume that the algorithm has converged. Default `1e-7`.}
#'     \item{cd.maxit}{Maximum number of coordinate-descent iterations for
#'       estimating the coefficients per outer loop iteration. Default `10000`.}
#'     \item{cd.tol}{Coordinate descent convergence tolerance. Default `1e-8`.}
#'     \item{tau2.upper}{Optional upper bound for the numerical
#'       optimization of \eqn{\tau^2}. If `NULL`, an upper bound
#'       is determined from the data.}
#'   }
#' @return
#' An object of class `"lrma"`, containing:
#'
#' \describe{
#'   \item{coef}{Named numeric vector of regression
#'     coefficients on the original moderator scales.}
#'   \item{coef_std}{Named numeric vector of
#'     coefficients on the scales used during estimation.}
#'   \item{tau2}{Estimated between-study variance \eqn{\tau^2}.}
#'   \item{lambda}{Regularization parameter used for estimation.}
#'   \item{fitted_values}{Fitted values based on the fixed effects.}
#'   \item{residuals}{Observed effect sizes minus fitted values.}
#'   \item{x}{Moderator matrix used to fit the model.}
#'   \item{y}{Effect sizes used to fit the model.}
#'   \item{vi}{Sampling variances used to fit the model.}
#'   \item{standardize}{Whether moderators were standardized.}
#'   \item{center}{Moderator centering values used in estimation.}
#'   \item{scale}{Moderator scaling values used in estimation.}
#'   \item{intercept}{Whether an intercept was included.}
#'   \item{objective}{Final value of the penalized objective function.}
#'   \item{convergence}{Convergence code: `0` indicates successful
#'     convergence and `1` indicates that at least one convergence
#'     condition was not satisfied.}
#'   \item{iterations}{Number of outer optimization iterations.}
#'   \item{cd.converged}{Logical indicating whether coordinate
#'     descent converged in the final outer iteration.}
#'   \item{call}{Matched function call.}
#' }
#' @method lrma default
#' @export
#' @rdname lrma
lrma.default <- function(
    x,
    y,
    vi,
    standardize = TRUE,
    intercept = TRUE,
    lambda,
    tau2_start = NULL,
    beta_start = NULL,
    control = list(),
    ...) {

  if (missing(lambda) || length(lambda) != 1L ||
      !is.finite(lambda) || lambda < 0)
    stop("'lambda' must be a finite, nonnegative number.")

  x <- as.matrix(x)
  storage.mode(x) <- "double"
  y <- as.numeric(y)
  vi <- as.numeric(vi)

  n <- length(y)
  p <- ncol(x)

  if (nrow(x) != n || length(vi) != n)
    stop("Incompatible dimensions.")

  if (any(!is.finite(c(x, y, vi))) || any(vi <= 0))
    stop("Invalid data or sampling variances.")

  if (p < 1L)
    stop("At least one moderator is required.")

  if (is.null(colnames(x)))
    colnames(x) <- paste0("x", seq_len(p))

  moderator_names <- colnames(x)

  # 1. Standardize moderators
  center <- rep(0, p)
  scale <- rep(1, p)

  names(center) <- moderator_names
  names(scale) <- moderator_names

  if (standardize) {

    center <- colMeans(x)
    scale <- apply(x, 2, sd)

    if (any(!is.finite(scale)) || any(scale == 0))
      stop("Moderators must have nonzero variance.")

    xs <- sweep(x, 2, center, "-")
    xs <- sweep(xs, 2, scale, "/")

  } else {
    xs <- x
  }

  X <- if (intercept) {
    cbind("(Intercept)" = 1, xs)
  } else {
    xs
  }

  q <- ncol(X)

  # 2. Controls
  defaults <- list(
    maxit = 200,
    tol = 1e-7,
    cd.maxit = 10000,
    cd.tol = 1e-8,
    tau2.upper = NULL
  )

  ctrl <- modifyList(defaults, control)

  ## 3. Initialize parameters

  if (is.null(tau2_start)) {
    tau2 <- max(0, var(y) - mean(vi))
  } else {
    tau2 <- tau2_start
  }

  if (!is.finite(tau2) || tau2 < 0)
    stop("Invalid tau2_start.")

  beta <- if (is.null(beta_start)) {
    numeric(q)
  } else {
    as.numeric(beta_start)
  }

  if (length(beta) != q)
    stop("Incorrect length of beta_start.")

  # 4. Penalized marginal negative log-likelihood
  objective <- function(beta, tau2) {

    V <- vi + tau2
    r <- y - drop(X %*% beta)

    0.5 * (
      sum(log(V)) +
        sum(r^2 / V)
    ) +
      lambda * sum(abs(
        if (intercept) beta[-1L] else beta
      ))
  }

  # 5. Alternating optimization

  converged <- FALSE
  history <- numeric(ctrl$maxit)

  for (iter in seq_len(ctrl$maxit)) {

    beta_old <- beta
    tau2_old <- tau2

    ## Step A: coordinate descent for beta
    w <- 1 / (vi + tau2)

    cd <- lasso_cd_cpp(
      X = X,
      y = y,
      w = w,
      lambda = lambda,
      intercept = intercept,
      beta_start = beta,
      tol = ctrl$cd.tol,
      maxit = ctrl$cd.maxit
    )

    beta <- cd$beta

    ## Step B: optimize tau2 conditional on beta
    r <- y - drop(X %*% beta)

    negll_tau2 <- function(t) {
      0.5 * sum(
        log(vi + t) +
          r^2 / (vi + t)
      )
    }

    ## Numerical upper bound
    upper <- ctrl$tau2.upper

    if (is.null(upper)) {
      upper <- max(
        var(y),
        mean(vi),
        tau2,
        1e-4
      ) * 100
    }
# Here
    opt <- optim(
      par = tau2,
      fn = function(z) negll_tau2(z[1]),
      method = "L-BFGS-B",
      lower = 0,
      upper = upper
    )

    # opt <- optimize_tau_newton_cpp(
    #   r = r,
    #   vi = vi,
    #   start = tau2,
    #   upper = upper
    # )

    tau2 <- opt$par[1]

    history[iter] <- objective(beta, tau2)

    ## Convergence check
    beta_change <- max(abs(beta - beta_old))
    tau_change <- abs(tau2 - tau2_old)

    if (max(beta_change, tau_change) <
        ctrl$tol * (1 + max(abs(c(beta_old, tau2_old))))) {

      converged <- TRUE
      break
    }
  }

  history <- history[seq_len(iter)]

  # 6. Back-transform coefficients

  beta_std <- beta
  names(beta_std) <- colnames(X)

  if (standardize) {

    if (intercept) {

      b <- beta[-1L] / scale

      b0 <- beta[1L] - sum(center * b)

      beta_original <- c(
        "(Intercept)" = b0,
        setNames(b, moderator_names)
      )

    } else {

      beta_original <- setNames(
        beta / scale,
        moderator_names
      )
    }

  } else {

    beta_original <- beta_std
  }

  # 7. Fitted values and output

  X_original <- if (intercept) {
    cbind("(Intercept)" = 1, x)
  } else {
    x
  }

  fitted_values <- drop(X_original %*% beta_original)

  out <- list(
    coef = beta_original,
    coef_std = beta_std,
    tau2 = tau2,
    lambda = lambda,
    fitted_values = fitted_values,
    residuals = y - fitted_values,
    x = x,
    y = y,
    vi = vi,
    standardize = standardize,
    center = center,
    scale = scale,
    intercept = intercept,
    objective = objective(beta, tau2),
    convergence = if (converged && cd$converged &&
                      opt$convergence == 0L) 0L else 1L,
    iterations = iter,
    cd.converged = cd$converged,
    call = match.call()
  )

  class(out) <- c("lrma", class(out))
  return(out)
}

#' @method coef lrma
#' @export
coef.lrma <- function(object, standardized = FALSE, ...) {

  if (standardized) {
    object$coef_std
  } else {
    object$coef
  }
}

#' @method fitted lrma
#' @export
fitted.lrma <- function(object, ...) {
  object$fitted_values
}

#' @method residuals lrma
#' @export
residuals.lrma <- function(object, ...) {
  object$residuals
}

#' @method print lrma
#' @export
print.lrma <- function(x, ...) {

  cat("LASSO-regularized meta-regression\n\n")

  cat("lambda:", signif(x$lambda, 5), "\n")
  cat("tau^2:  ", signif(x$tau2, 5), "\n")

  cat("Coefficients:\n")
  print(x$coef)

  if (x$convergence != 0L) {
    cat("\nOptimizer convergence code:", x$convergence, "\n")
  }

  invisible(x)
}


#' Cross-Validation for LASSO-Regularized Meta-Regression
#'
#' Performs k-fold cross-validation for LASSO-regularized mixed-effects
#' meta-regression using [lrma()]. The function selects the regularization
#' parameter \eqn{\lambda} by minimizing out-of-sample prediction error.
#' @inheritParams lrma
#' @param lambda_sequence Numeric vector of nonnegative regularization
#' parameters. Larger values imply stronger shrinkage of moderator coefficients
#' toward zero. If `NULL` (the default), a data-derived sequence is obtained
#' using [lambda_range()].
#' @param folds Either an atomic integer indicating the number of
#' cross-validation folds to use, or an integer vector of fold IDs for each
#' observation. Default is `5`, for 5-fold cross-validation.
#' @param metric Character string specifying the cross-validation
#' loss function. Either `"weighted_mse"` (default) or `"mse"`.
#' @details
#' The function fits a sequence of LASSO-regularized meta-regression
#' models and evaluates their predictive performance using k-fold
#' cross-validation.
#'
#' If no vector of fold IDs is provided to `folds`, then the observations are
#' approximately equally divided into folds. For each value of \eqn{\lambda},
#' the model is fitted using all but one subset and evaluated on the held-out
#' observations. This procedure is repeated for every fold.
#'
#' The cross-validation criterion is specified by `metric`:
#'
#' * `"weighted_mse"` (default): inverse-sampling-variance-weighted
#'   mean squared prediction error, using weights \eqn{1/v_i}.
#' * `"mse"`: ordinary mean squared prediction error.
#'
#' Predictions for held-out observations are based on the fixed
#' effects. The expected random effect for a new study is zero.
#'
#' Following recommendations in the literature, the model is returned for two
#' values of \eqn{\lambda}:
#'
#' * `lambda_min`: the value of \eqn{\lambda} giving the minimum
#'   mean cross-validated prediction error.
#' * `lambda_1se`: the largest (most regularizing) value of \eqn{\lambda} for
#'   which the mean cross-validated prediction error is within one
#'   standard error of `lambda_min`. This favors a more strongly regularized and
#'   thus parsimonious model.
#' @return
#' An object of class `"cv.lrma"`, containing:
#'
#' \describe{
#'   \item{lambda_min}{Value of lambda minimizing cross-validation error.}
#'   \item{lambda_1se}{Largest lambda within one standard error of
#'     the minimum cross-validation error.}
#'   \item{cv_results}{Data frame containing lambda values, mean
#'     cross-validation errors, and their standard errors.}
#'   \item{fold_id}{Vector identifying the fold assigned to
#'     each observation.}
#'   \item{metric}{Cross-validation loss function.}
#'   \item{fit}{An `"lrma"` object fitted to the complete dataset
#'     using `lambda_min`.}
#'   \item{fit_1se}{An `"lrma"` object fitted to the complete dataset
#'     using `lambda_1se`.}
#'   \item{call}{Matched function call.}
#' }
#'
#' @examples
#' \dontrun{
#' # Cross-validated LASSO meta-regression
#' data("curry")
#' df <- data.frame(curry[, c("d", "vi")],
#' model.matrix(d ~ sex + age + donorcode, data = curry)[, -1])
#' res_cv <- pema:::cv.lrma.formula(
#'   d ~ sex + age + donorcodeTypical,
#'   data = df,
#'   vi = "vi",
#'   standardize = TRUE,
#'   folds = 5
#' )
#'
#' # Selected penalty values
#' res_cv$lambda_min
#' res_cv$lambda_1se
#'
#' # Plot cross-validation curve
#' plot(res_cv)
#'
#' # Coefficients at minimum cross-validation error
#' coef(res_cv$fit)
#'
#' # Coefficients using the one-standard-error rule
#' coef(res_cv$fit_1se)
#'
#' # Predict at selected penalty values
#' head(predict(res_cv, newdata = df, lambda = "min"))
#' head(predict(res_cv, newdata = df, lambda = "1se"))
#'
#' # Predict at a specified penalty
#' head(predict(res_cv, newdata = df, lambda = 0.1))
#' }
#'
#' @export
cv.lrma <- function(x,
                    lambda_sequence = NULL,
                    folds = 5,
                    metric = c("weighted_mse", "mse"),
                    standardize = TRUE,
                    ...) {
  UseMethod("cv.lrma")
}


#' @method cv.lrma formula
#' @rdname cv.lrma
#' @export
cv.lrma.formula <- function(formula,
                            data,
                            vi = "vi",
                            lambda_sequence = NULL,
                            folds = 5,
                            metric = c("weighted_mse", "mse"),
                            standardize = TRUE,
                            ...) {

  metric <- match.arg(metric)

  if (is.character(vi) && length(vi) == 1L) {
    if (!vi %in% names(data)) {
      stop("Variable '", vi, "' not found in 'data'.")
    }
    vi_vec <- data[[vi]]
    data[[vi]] <- NULL
  } else {
    vi_vec <- vi
  }

  mf <- model.frame(
    formula = formula,
    data = data,
    na.action = na.pass
  )

  y <- model.response(mf)
  X <- model.matrix(formula, data = mf)

  intercept <- attr(terms(formula, data = mf), "intercept") == 1L

  if (intercept && "(Intercept)" %in% colnames(X)) {
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  }

  keep <- complete.cases(y, vi_vec, X)

  if (!all(keep)) {
    warning(sum(!keep), " observation(s) removed because of missing values.")
  }
  if (is.null(lambda_sequence)) {
    lambda_sequence <- lambda_range(
      x = X[keep, , drop = FALSE],
      y = y[keep],
      vi = vi_vec[keep],
      standardize = standardize,
      intercept = intercept,
      lambda_max_ratio = 1.1,
      nlambda = 100
    )
  }
  out <- cv.lrma.default(
    x = X[keep, , drop = FALSE],
    y = y[keep],
    vi = vi_vec[keep],
    standardize = standardize,
    intercept = intercept,
    lambda_sequence = lambda_sequence,
    folds = folds,
    metric = metric,
    ...
  )

  out$call <- match.call()
  out$formula <- formula
  out$na.action <- which(!keep)

  out
}


#' @method cv.lrma default
#' @rdname cv.lrma
#' @export
cv.lrma.default <- function(
    x,
    y,
    vi,
    standardize = TRUE,
    intercept = TRUE,
    lambda_sequence = NULL,
    folds = 5,
    metric = c("weighted_mse", "mse"),
    ...) {
  metric <- match.arg(metric)

  y <- as.numeric(y)
  vi <- as.numeric(vi)

  if (is.data.frame(x)) {
    x <- data.matrix(x)
  } else {
    x <- as.matrix(x)
  }

  n <- length(y)

  if (length(vi) != n) {
    stop("'y' and 'vi' must have the same length.")
  }

  if (nrow(x) != n) {
    stop("'x' must have one row per effect size.")
  }

  if (is.null(lambda_sequence)) {
    lambda_sequence <- lambda_range(
      x = X[keep, , drop = FALSE],
      y = y[keep],
      vi = vi_vec[keep],
      standardize = standardize,
      intercept = intercept,
      lambda_max_ratio = 1.1,
      nlambda = 100
    )
  }
  if (any(!is.finite(lambda_sequence)) || any(lambda_sequence < 0)) {
    stop("All lambda values must be finite and non-negative.")
  }

  # Handle CV folds
  if(length(folds) == 1L){
    fold_id <- sample(
      rep(seq_len(folds), length.out = n)
    )
  } else {
    if(!isTRUE(length(folds) == length(y))){
      stop("When specifying a vector of fold IDs to 'folds', its length must be between 2 and the number of observations.")
    }
    fold_id <- as.integer(factor(folds))
    folds <- max(fold_id)
  }
  if (folds < 2L || folds > n) {
    stop("'folds' must be between 2 and the number of observations.")
  }

  fold_error <- matrix(
    NA_real_,
    nrow = length(lambda_sequence),
    ncol = folds
  )

  for (j in seq_along(lambda_sequence)) {

    for (f in seq_len(folds)) {

      test <- fold_id == f
      train <- !test

      fit <- tryCatch(
        lrma.default(
          x = x[train, , drop = FALSE],
          y = y[train],
          vi = vi[train],
          standardize = standardize,
          intercept = intercept,
          lambda = lambda_sequence[j],
          ...
        ),
        error = function(e) NULL
      )

      if (is.null(fit) || fit$convergence != 0L) {
        next
      }

      if (intercept) {

        X_test <- cbind(
          "(Intercept)" = 1,
          x[test, , drop = FALSE]
        )

      } else {

        X_test <- x[test, , drop = FALSE]
      }

      pred <- drop(
        X_test %*% fit$coef
      )

      sq_error <- (y[test] - pred)^2

      if (metric == "mse") {

        fold_error[j, f] <- mean(sq_error)

      } else {

        w <- 1 / vi[test]

        fold_error[j, f] <-
          sum(w * sq_error) / sum(w)
      }
    }
  }

  mean_error <- apply(
    fold_error,
    1L,
    function(z) {
      if (all(!is.finite(z))) {
        Inf
      } else {
        mean(z[is.finite(z)])
      }
    }
  )

  se_error <- apply(
    fold_error,
    1L,
    function(z) {

      z <- z[is.finite(z)]

      if (length(z) <= 1L) {
        return(NA_real_)
      }

      sd(z) / sqrt(length(z))
    }
  )

  min_id <- which.min(mean_error)
  lambda_min <- lambda_sequence[min_id]

  ## 1-SE rule
  cutoff <- mean_error[min_id] + se_error[min_id]

  if (is.finite(cutoff)) {

    eligible <- which(mean_error <= cutoff)
    lambda_1se <- max(lambda_sequence[eligible])

  } else {

    lambda_1se <- lambda_min
  }

  ## Fit selected models to complete data
  fit_min <- lrma.default(
    x = x,
    y = y,
    vi = vi,
    standardize = standardize,
    intercept = intercept,
    lambda = lambda_min,
    ...
  )

  fit_1se <- lrma.default(
    x = x,
    y = y,
    vi = vi,
    standardize = standardize,
    intercept = intercept,
    lambda = lambda_1se,
    ...
  )

  cv_table <- data.frame(
    lambda = lambda_sequence,
    error_mean = mean_error,
    error_se = se_error,
    fold_error
  )

  out <- list(
    lambda_min = lambda_min,
    lambda_1se = lambda_1se,
    cv_results = cv_table,
    fold_id = fold_id,
    folds = folds,
    metric = metric,
    fit = fit_min,
    fit_1se = fit_1se,
    call = match.call()
  )

  class(out) <- "cv.lrma"

  out
}


#' @method print cv.lrma
#' @export
print.cv.lrma <- function(x, ...) {

  cat("K-fold cross-validation for LASSO regularized meta-regression\n\n")

  cat("Number of folds:", length(unique(x$fold_id)), "\n")
  cat("CV criterion:    ", x$metric, "\n")
  cat("lambda_min:      ", signif(x$lambda_min, 5), "\n")
  cat("lambda_1se:      ", signif(x$lambda_1se, 5), "\n")

  invisible(x)
}


#' @method plot cv.lrma
#' @export
plot.cv.lrma <- function(x, y, ...) {

  cv <- x$cv_results

  log_lambda <- log(cv$lambda)
  error_mean <- cv$error_mean
  error_se <- cv$error_se

  # Plot mean CV errors
  plot(
    log_lambda, error_mean,
    type = "b",
    pch = 19,
    xlab = expression(log(lambda)),
    ylab = "Mean cross-validated error",
    ylim = range(
      error_mean - error_se,
      error_mean + error_se,
      na.rm = TRUE
    )
  )
  # Plot error bars
  arrows(
    x0 = log_lambda,
    y0 = error_mean - error_se,
    x1 = log_lambda,
    y1 = error_mean + error_se,
    angle = 90,
    code = 3,
    length = 0.04,
    col = "red"
  )
  # Indicate min and 1se lambda
  abline(
    v = log(x$lambda_min),
    lty = 2
  )

  abline(
    v = log(x$lambda_1se),
    lty = 3
  )

  invisible(x)
}


#' @method predict lrma
#' @export
predict.lrma <- function(object,
                         newdata = NULL,
                         ...) {
  if (is.null(newdata)) {
    return(object$fitted_values)
  }

  ## Construct moderator matrix
  if (!is.null(object$formula)) {

    ## Formula interface: preserve factor coding,
    ## transformations, and interaction terms.
    tt <- delete.response(terms(object$formula, data = newdata))

    X <- model.matrix(
      tt,
      data = newdata
    )

    if ("(Intercept)" %in% colnames(X)) {
      X <- X[, colnames(X) != "(Intercept)",
             drop = FALSE]
    }

  } else {

    ## Default interface
    X <- as.matrix(newdata)
    storage.mode(X) <- "double"
  }

  ## Match moderators by name
  moderator_names <- if (object$intercept) {
    names(object$coef)[-1L]
  } else {
    names(object$coef)
  }

  if (!all(moderator_names %in% colnames(X))) {
    stop("newdata is missing required moderators.")
  }

  X <- X[, moderator_names, drop = FALSE]

  ## Construct prediction design matrix
  if (object$intercept) {
    X <- cbind("(Intercept)" = 1, X)
  }

  return(drop(X %*% object$coef))
}


#' @method predict cv.lrma
#' @export
predict.cv.lrma <- function(object,
                            newdata = NULL,
                            lambda = "min",
                            ...) {
  ## Resolve lambda
  if (is.character(lambda)) {

    lambda <- match.arg(lambda, c("min", "1se"))

    if (lambda == "min") {
      fit <- object$fit
    } else {
      fit <- object$fit_1se
    }

  } else if (is.numeric(lambda) &&
             length(lambda) == 1L &&
             is.finite(lambda) &&
             lambda >= 0) {

    ## Reuse already fitted models where possible
    if (isTRUE(lambda == object$lambda_min)) {
      fit <- object$fit
    } else if (isTRUE(lambda == object$lambda_1se)) {
      fit <- object$fit_1se
    } else {
      ## Requires training data stored in CV object
      if (is.null(object$fit$x) ||
          is.null(object$fit$y) ||
          is.null(object$fit$vi)) {
        stop(
          "The CV object does not contain training data. ",
          "Store x, y, and vi in cv.lrma.default() ",
          "to enable prediction at arbitrary lambda values."
        )
      }

      fit <- lrma.default(
        x = object$fit$x,
        y = object$fit$y,
        vi = object$fit$vi,
        standardize = object$standardize,
        intercept = object$intercept,
        lambda = lambda,
        ...
      )

      if (fit$convergence != 0L) {
        warning("Refitted model did not converge.")
      }

      ## Preserve formula metadata for prediction
      fit$formula <- object$formula
    }

  } else {

    stop(
      "'lambda' must be 'min', '1se', ",
      "or a nonnegative numeric value."
    )
  }
  return(predict(fit, newdata = newdata))
}



