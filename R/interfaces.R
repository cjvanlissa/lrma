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

.lrma_extract_fit <- function(path, index,
                              x, y, vi,
                              standardize,
                              intercept,
                              call = NULL) {

  beta_original <- path$coef[, index]
  beta_std <- path$coef_std[, index]

  X_original <- if (intercept) {
    cbind("(Intercept)" = 1, x)
  } else {
    x
  }

  fitted_values <- drop(
    X_original %*% beta_original
  )

  out <- list(
    coef = beta_original,
    coef_std = beta_std,
    tau2 = path$tau2[index],
    lambda = path$lambda[index],
    fitted_values = fitted_values,
    residuals = y - fitted_values,
    x = x,
    y = y,
    vi = vi,
    standardize = standardize,
    center = path$center,
    scale = path$scale,
    intercept = intercept,
    objective = path$objective[index],
    convergence = path$convergence[index],
    iterations = path$iterations[index],
    cd.converged = path$cd.converged[index],
    call = call
  )

  class(out) <- "lrma_new"
  out
}

lrma_new <- function(x, y, vi, standardize = TRUE, intercept = TRUE,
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

cv.lrma_new <- function(formula, data, vi = 'vi', lambda_sequence = NULL,
                    folds = 5, metric = c('weighted_mse', 'mse'),
                    standardize = TRUE, ...) {
  call <- match.call()
  metric <- match.arg(metric)
  dots <- list(...)
  allowed <- c('intercept', 'control', 'seed', 'tau2_start', 'beta_start')
  if (any(!names(dots) %in% allowed) || (length(dots) &&
      (is.null(names(dots)) || any(!nzchar(names(dots))))))
    stop('Unsupported or unnamed argument in ...')
  intercept <- if (is.null(dots$intercept)) TRUE else dots$intercept
  control <- if (is.null(dots$control)) list() else dots$control
  seed <- dots$seed
  tau2_start <- dots$tau2_start
  beta_start <- dots$beta_start

  if (!is.data.frame(data)) stop('data must be a data.frame.')
  # vi may be a column or numeric vector
  if (is.character(vi) && length(vi) == 1L) {
    if (!vi %in% names(data)) {
      stop("Variable '", vi, "' not found in 'data'.")
    }
    vi_vec <- data[[vi]]
    data[[vi]] <- NULL
  } else {
    vi_vec <- vi
  }

  mf <- model.frame(formula, data = data, na.action = na.pass)
  y <- model.response(mf)
  if (!is.numeric(y) || !is.null(dim(y))) stop('Response must be numeric.')
  if (!is.numeric(vi_vec) || length(vi_vec) != length(y)) stop('Invalid vi.')
  tt <- terms(mf, data = data)
  if (attr(tt, 'intercept') == 0L && intercept)
    stop('Formula omits the intercept; set intercept = FALSE.')
  mm <- model.matrix(tt, mf)
  xlevels <- stats::.getXlevels(tt, mf)
  ctrst <- attr(mm, "contrasts")
  mm <- mm[, colnames(mm) != '(Intercept)', drop = FALSE]
  if (!ncol(mm)) stop('At least one moderator is required.')

  keep <- is.finite(y) & is.finite(vi_vec) & vi_vec > 0 &
    rowSums(!is.finite(mm)) == 0L
  y <- y[keep]
  vi_vec <- vi_vec[keep]
  mm <- mm[keep, , drop = FALSE]
  n <- length(y)
  if (n < 3L) stop('Not enough complete observations.')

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

  if (is.null(lambda_sequence)) {
    xc <- if (standardize) scale(mm) else mm
    if (any(!is.finite(xc))) stop('Cannot generate lambda grid: constant moderator.')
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
                      beta_start = beta_start, control = control)
    design <- if (intercept) cbind(1, mm[test, , drop = FALSE]) else
      mm[test, , drop = FALSE]
    errors <- sweep(design %*% path$coef, 1L, y[test], '-')^2
    wt <- if (metric == 'weighted_mse') 1 / vi_vec[test] else rep(1, sum(test))
    weight_total[f] <- sum(wt)
    loss[f, ] <- colSums(errors * wt) / weight_total[f]
  }

  # Mean CV error pooled across held-out observations (or precision weights).
  #cvm <- drop(crossprod(weight_total, loss)) / sum(weight_total)
  cvm <- colMeans(loss)
  # Standard error across fold losses (each fold is a replicate).
  # This is the usual fold-level 1-SE heuristic, not an independent-sample SE.
  cvsd <- apply(loss, 2L, sd) / sqrt(folds)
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
  fit_min <- .lrma_extract_fit(
    full_path, i_min,
    x = mm, y = y, vi = vi_vec,
    standardize = standardize,
    intercept = intercept,
    call = match.call()
  )

  fit_1se <- .lrma_extract_fit(
    full_path, i_1se,
    x = mm, y = y, vi = vi_vec,
    standardize = standardize,
    intercept = intercept,
    call = match.call()
  )
  fit_1se$formula <- fit_min$formula <- formula
  fit_1se$xlevels <- fit_min$xlevels <- xlevels
  fit_1se$contrasts <- fit_min$contrasts <- ctrst

  out <- list(lambda_min = lambda_min,
              lambda_1se = lambda_1se,
              cv_results = cv_results,
              path = full_path,
              fold_id = fold_id,
              folds = folds,
              metric = metric,
              fit = fit_min,
              fit_1se = fit_1se,
              call = call)
  class(out) <- c('cv.lrma_new', 'list')
  out
}

#' @method predict lrma_new
#' @export
predict.lrma_new <- function(object,
                             newdata = NULL,
                             ...) {

  if (is.null(newdata)) {
    return(object$fitted_values)
  }

  ## Construct moderator matrix
  if (!is.null(object$formula)) {

    ## Remove response from formula
    tt <- delete.response(
      terms(object$formula, data = newdata)
    )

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


#' @method print cv.lrma_new
#' @export
print.cv.lrma_new <- function(x, ...) {

  cat("K-fold cross-validation for LASSO regularized meta-regression\n\n")

  cat("Number of folds:", length(unique(x$fold_id)), "\n")
  cat("CV criterion:    ", x$metric, "\n")
  cat("lambda_min:      ", signif(x$lambda_min, 5), "\n")
  cat("lambda_1se:      ", signif(x$lambda_1se, 5), "\n")

  invisible(x)
}


#' @method plot cv.lrma_new
#' @export
plot.cv.lrma_new <- function(x, y, ...) {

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

#' @method predict cv.lrma_new
#' @export
predict.cv.lrma_new <- function(object,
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

    if (identical(lambda, object$lambda_min)) {

      fit <- object$fit

    } else if (identical(lambda, object$lambda_1se)) {

      fit <- object$fit_1se

    } else {

      ## Retrieve full-data path
      path <- attr(object$cv_results, "path")

      if (is.null(path)) {
        stop("No regularization path stored in CV object.")
      }

      ## Find requested lambda
      index <- match(lambda, path$lambda)

      if (is.na(index)) {
        stop(
          "Requested lambda is not in the fitted path. ",
          "Use a value from object$cv_results$lambda."
        )
      }

      ## Construct lrma_new object from stored path
      reference <- object$fit

      fit <- .lrma_extract_fit(
        path = path,
        index = index,
        x = reference$x,
        y = reference$y,
        vi = reference$vi,
        standardize = reference$standardize,
        intercept = reference$intercept,
        call = reference$call
      )

      ## Preserve formula metadata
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
