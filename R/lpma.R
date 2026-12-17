.lrma_extract <- function(path, index, x, y, vi, call) {
  x <- as.matrix(x)
  storage.mode(x) <- 'double'
  fitted_values <- drop((if (path$intercept) cbind(1, x) else x) %*%
                          path$coef[, index, drop = FALSE])
  beta_original <- path$coef[, index]
  beta_std <- path$coef_std[, index]
  names(beta_original) <- rownames(path$coef)
  names(beta_std) <- rownames(path$coef_std)
  out <- list(
    coef = beta_original,
    coef_std = beta_std,
    tau2 = unname(path$tau2[index]),
    lambda = unname(path$lambda[index]),
    fitted_values = fitted_values,
    residuals = as.numeric(y) - fitted_values,
    x = x,
    y = as.numeric(y),
    vi = as.numeric(vi),
    standardize = path$standardize,
    center = path$center,
    scale = path$scale,
    intercept = path$intercept,
    objective = unname(path$objective[index]),
    convergence = unname(path$convergence[index]),
    iterations = unname(path$iterations[index]),
    cd.converged = unname(path$cd.converged[index]),
    call = call
  )
  class(out) <- c('lrma', 'list')
  out
}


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
#' res <- lrma(d ~ ., data = df, lambda = 0.1)
#' coef(res)
lrma <- function(x, ...) {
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
lrma.formula <- function(x,
                         data,
                         vi = "vi",
                         standardize = TRUE,
                         lambda,
                         ...){

  formula <- x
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

  contrasts_arg <- attr(X, "contrasts")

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
  fit$terms <- stats::delete.response(stats::terms(mf))
  fit$xlevels <- stats::.getXlevels(stats::terms(mf), mf)
  fit$contrasts <- contrasts_arg
  fit$na.action <- which(!keep)
  return(fit)
}


#' @param x An k x m numeric matrix, where k is the number of effect sizes and m
#' is the number of moderators.
#' @param y A numeric vector of k effect sizes.
#' @param intercept Logical. Whether to include an intercept in the model.
#' Defaults to `TRUE`. The intercept is never penalized.
#' @param tau2_start Starting value for `tau2`.  If NULL, the path solver determines the starting value.
#' @param beta_start Vector of starting values for `coefficients`, including the
#' intercept when present. If NULL, the path solver determines starting coefficients.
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
lrma.default <- function(x, y, vi, standardize = TRUE, intercept = TRUE,
                         lambda, tau2_start = NULL, beta_start = NULL,
                         control = list(), ...) {
  call <- match.call()
  if (missing(lambda) || length(lambda) != 1L)
    stop("'lambda' must be a single nonnegative finite value.")
  path <- lrma_path(x, y, vi, lambda = lambda,
                    standardize = standardize, intercept = intercept,
                    tau2_start = tau2_start, beta_start = beta_start,
                    control = control, fitted = FALSE)
  .lrma_extract(path, 1L, x, y, vi, call)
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
#' Additional arguments include `seed`, an optional seed for fold assignment,
#' and optimization settings passed to the path solver.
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
#' res_cv <- cv.lrma(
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
cv.lrma <- function(x, ...) {
  UseMethod("cv.lrma")
}


#' @method cv.lrma formula
#' @rdname cv.lrma
#' @export
cv.lrma.formula <- function(x, data, vi = "vi",
                            lambda_sequence = NULL, folds = 5,
                            metric = c("weighted_mse", "mse"),
                            standardize = TRUE, ...) {
  cl <- match.call()
  formula <- x
  if (is.character(vi) && length(vi) == 1L) {
    if (!vi %in% names(data)) stop("Sampling variance column not found.")
    v <- data[[vi]]
    data[[vi]] <- NULL
  } else v <- vi
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  tt <- stats::terms(mf)
  y <- stats::model.response(mf)
  mm <- stats::model.matrix(tt, mf)
  ctr <- attr(mm, "contrasts")
  intercept <- attr(tt, "intercept") == 1L
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  if (length(v) != length(y)) stop("Invalid sampling variance length.")
  keep <- stats::complete.cases(y, v, mm)
  if (!all(keep)) warning(sum(!keep), " observation(s) removed due to missing values.")
  if (length(folds) > 1L) {
    if (length(folds) != length(y)) stop("Invalid fold IDs.")
    folds <- folds[keep]
  }
  out <- cv.lrma.default(mm[keep, , drop = FALSE], y[keep], v[keep],
                         standardize = standardize, intercept = intercept,
                         lambda_sequence = lambda_sequence, folds = folds,
                         metric = metric, ...)
  for (nm in c("fit", "fit_1se")) {
    out[[nm]]$formula <- formula
    out[[nm]]$terms <- stats::delete.response(tt)
    out[[nm]]$xlevels <- stats::.getXlevels(tt, mf)
    out[[nm]]$contrasts <- ctr
  }
  out$formula <- formula
  out$na.action <- which(!keep)
  out$call <- cl
  out
}

#' @method cv.lrma default
#' @rdname cv.lrma
#' @export
cv.lrma.default <- function(x, y, vi, standardize = TRUE, intercept = TRUE,
                            lambda_sequence = NULL, folds = 5,
                            metric = c("weighted_mse", "mse"), ...) {
  call <- match.call()
  metric <- match.arg(metric)
  dots <- list(...)
  allowed <- c("control", "seed", "tau2_start", "beta_start")
  if (length(dots) && (is.null(names(dots)) || any(!names(dots) %in% allowed)))
    stop("Unsupported or unnamed argument in ...")
  control <- if (is.null(dots$control)) list() else dots$control
  seed <- dots$seed
  tau2_start <- dots$tau2_start
  beta_start <- dots$beta_start
  mm <- as.matrix(x)
  vi_vec <- as.numeric(vi)
  y <- as.numeric(y)
  n <- length(y)
  if (!is.numeric(mm) || nrow(mm) != n || length(vi_vec) != n ||
      !ncol(mm) || any(!is.finite(c(mm, y, vi_vec))) || any(vi_vec <= 0))
    stop("Invalid data or sampling variances.")
  if (n < 3L) stop("Not enough observations.")
  if (length(folds) == 1L) {
    if (!is.numeric(folds) || !is.finite(folds) || folds != as.integer(folds) ||
        folds < 2L || folds > n) stop('Invalid number of folds.')
    if (!is.null(seed)) {
      has_seed <- exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
      if (has_seed) old_seed <- get('.Random.seed', envir = .GlobalEnv)
      on.exit(if (has_seed) assign('.Random.seed', old_seed, envir = .GlobalEnv)
              else if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE))
                rm('.Random.seed', envir = .GlobalEnv), add = TRUE)
      set.seed(seed)
    }
    fold_id <- sample(rep(seq_len(folds), length.out = n))
  } else {
    if (length(folds) != n || anyNA(folds)) stop('Invalid fold IDs.')
    fold_id <- match(folds, unique(folds))
    folds <- length(unique(fold_id))
    if (folds < 2L) stop('Need at least two folds.')
  }
  if (any(tabulate(fold_id, folds) > n - 2L))
    stop('Every training fold must contain at least two observations.')

  constant <- apply(mm, 2L, function(z) all(z == z[1L]))
  if (any(constant)) stop("Moderators must have nonzero variance.")

  if (is.null(lambda_sequence)) {
    if (standardize) {
      center <- if (intercept) colMeans(mm) else rep(0, ncol(mm))
      scale <- apply(mm, 2L, sd)
      scale[!is.finite(scale) | scale == 0] <- 1
      xc <- sweep(sweep(mm, 2L, center, '-'), 2L, scale, '/')
      if (intercept) xc[, constant] <- 0
    } else xc <- mm
    t0 <- max(0, var(y) - mean(vi_vec))
    w <- 1 / (vi_vec + t0)
    b0 <- if (intercept) sum(w * y) / sum(w) else 0
    lmax <- max(abs(drop(crossprod(xc, w * (y - b0)))))
    if (!is.finite(lmax) || lmax <= 0) lmax <- 1
    lambda_sequence <- exp(seq(log(lmax), log(lmax * 1e-3), length.out = 100L))
  }
  if (!is.numeric(lambda_sequence) || !length(lambda_sequence) ||
      any(!is.finite(lambda_sequence)) || any(lambda_sequence < 0) ||
      anyDuplicated(lambda_sequence))
    stop('lambda_sequence must contain distinct finite nonnegative values.')

  K <- length(lambda_sequence)
  loss <- matrix(NA_real_, folds, K)
  weight_total <- numeric(folds)
  for (f in seq_len(folds)) {
    train <- fold_id != f
    test <- !train
    path <- lrma_path(mm[train, , drop = FALSE], y[train], vi_vec[train],
                      lambda = lambda_sequence, standardize = standardize,
                      intercept = intercept, tau2_start = tau2_start,
                      beta_start = beta_start, control = control,
                      .allow_constant = TRUE)
    design <- if (intercept) cbind(1, mm[test, , drop = FALSE]) else
      mm[test, , drop = FALSE]
    errors <- sweep(design %*% path$coef, 1L, y[test], '-')^2
    wt <- if (metric == 'weighted_mse') 1 / vi_vec[test] else rep(1, sum(test))
    weight_total[f] <- sum(wt)
    loss[f, ] <- colSums(errors * wt) / weight_total[f]
    loss[f, path$convergence != 0L] <- NA_real_
  }

  # Mean CV error pooled across held-out observations (or precision weights).
  #cvm <- drop(crossprod(weight_total, loss)) / sum(weight_total)
  cvm <- colMeans(loss)
  # Standard error across fold losses (each fold is a replicate).
  # This is the usual fold-level 1-SE heuristic, not an independent-sample SE.
  cvsd <- apply(loss, 2L, sd) / sqrt(folds)
  if (!any(is.finite(cvm))) stop("No lambda converged in every fold.")
  i_min <- which.min(cvm)
  eligible <- which(cvm <= cvm[i_min] + cvsd[i_min])
  i_1se <- eligible[which.max(lambda_sequence[eligible])]
  lambda_min <- lambda_sequence[i_min]
  lambda_1se <- lambda_sequence[i_1se]
  full_path <- lrma_path(mm, y, vi_vec, lambda = lambda_sequence,
                         standardize = standardize, intercept = intercept,
                         tau2_start = tau2_start, beta_start = beta_start,
                         control = control)

  cv_results <- data.frame(lambda = lambda_sequence, error_mean = cvm,
                           error_se = cvsd, t(full_path$coef), check.names = FALSE)
  fit_min <- .lrma_extract(full_path, i_min, mm, y, vi_vec, call)
  fit_1se <- .lrma_extract(full_path, i_1se, mm, y, vi_vec, call)
  if (any(c(fit_min$convergence, fit_1se$convergence) != 0L))
    warning("At least one final model did not converge.")
  structure(list(lambda_min = lambda_min, lambda_1se = lambda_1se,
                 cv_results = cv_results, path = full_path, fold_id = fold_id,
                 folds = folds, metric = metric, fit = fit_min,
                 fit_1se = fit_1se, call = call), class = "cv.lrma")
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

    ## Remove response from formula
    tt <- object$terms
    if (is.null(tt)) tt <- stats::delete.response(stats::terms(object$formula, data = newdata))

    ## Use stored factor levels when available
    mf <- model.frame(
      tt,
      data = newdata,
      xlev = object$xlevels,
      na.action = na.pass
    )

    X <- model.matrix(
      tt,
      data = mf,
      contrasts.arg = object$contrasts
    )

    ## Remove model.matrix intercept
    if ("(Intercept)" %in% colnames(X)) {
      X <- X[
        , colnames(X) != "(Intercept)",
        drop = FALSE
      ]
    }

  } else {

    ## Default matrix interface
    X <- as.matrix(newdata)
    storage.mode(X) <- "double"

    ## Allow a vector for one observation
    if (is.null(dim(newdata)) &&
        length(newdata) == length(object$coef) -
        as.integer(object$intercept)) {

      X <- matrix(X, nrow = 1L)

      colnames(X) <- if (object$intercept) {
        names(object$coef)[-1L]
      } else {
        names(object$coef)
      }
    }
  }

  ## Moderator names
  moderator_names <- if (object$intercept) {
    names(object$coef)[-1L]
  } else {
    names(object$coef)
  }

  ## Check dimensions and column names
  if (is.null(colnames(X))) {

    if (ncol(X) != length(moderator_names)) {
      stop("Incorrect number of moderators in newdata.")
    }

    colnames(X) <- moderator_names
  }

  if (!all(moderator_names %in% colnames(X))) {
    stop("newdata is missing required moderators.")
  }

  X <- X[, moderator_names, drop = FALSE]

  if (any(!is.finite(X))) {
    stop("newdata contains non-finite moderator values.")
  }

  ## Construct design matrix
  if (object$intercept) {
    X <- cbind("(Intercept)" = 1, X)
  }

  drop(X %*% object$coef)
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

#' @method predict cv.lrma
#' @export
predict.cv.lrma <- function(object,
                            newdata = NULL,
                            lambda = "min",
                            ...) {

  if (is.character(lambda)) {

    lambda <- match.arg(lambda, c("min", "1se"))

    fit <- if (lambda == "min") {
      object$fit
    } else {
      object$fit_1se
    }

  } else if (
    is.numeric(lambda) &&
    length(lambda) == 1L &&
    is.finite(lambda) &&
    lambda >= 0
  ) {

    if (isTRUE(lambda == object$lambda_min)) {

      fit <- object$fit

    } else if (isTRUE(lambda == object$lambda_1se)) {

      fit <- object$fit_1se

    } else {

      ## Retrieve full-data path
      path <- object$path

      if (is.null(path)) {
        stop("No regularization path stored in CV object.")
      }

      ## Find requested lambda
      index <- match(lambda, path$lambda)

      reference <- object$fit
      fit <- if (is.na(index)) {
        lrma.default(reference$x, reference$y, reference$vi,
                     standardize = reference$standardize,
                     intercept = reference$intercept, lambda = lambda, ...)
      } else {
        .lrma_extract(path, index, reference$x, reference$y,
                      reference$vi, reference$call)
      }

      ## Preserve formula metadata
      fit$terms <- reference$terms
      fit$formula <- reference$formula
      fit$xlevels <- reference$xlevels
      fit$contrasts <- reference$contrasts
    }

  } else {

    stop(
      "'lambda' must be 'min', '1se', ",
      "or a nonnegative numeric value."
    )
  }

  predict(fit, newdata = newdata)
}
