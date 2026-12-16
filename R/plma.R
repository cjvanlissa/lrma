#' Refit a Meta-Regression Model after Moderator Selection
#'
#' Fits an unpenalized mixed-effects meta-regression model using
#' a previously selected subset of moderators.
#'
#' @inheritParams lrma
#' @param selected Character vector of selected moderator names,
#'   integer vector of column indices, or logical vector indicating
#'   which columns of `x` are selected.
#' @param method Character string specifying the heterogeneity
#'   estimator passed to [metafor::rma()]. Defaults to `"REML"`.
#' @return An object of class `"rma.uni"`.
#' @details
#' If no moderators are selected, an intercept-only model is fitted
#' when `intercept = TRUE`.
#' Conventional inference for the refitted model does not account
#' for uncertainty introduced by moderator selection.
#' @export
refit_rma <- function(x, y, vi, selected,
                      intercept = TRUE,
                      method = "REML", ...) {

  x <- as.matrix(x)
  y <- as.numeric(y)
  vi <- as.numeric(vi)

  p <- ncol(x)
  if(!requireNamespace("metafor", quietly = TRUE)){
    stop("Post-LASSO meta-regression requires the `metafor` package to be installed. Run `install.packages('metafor')`.")
  }
  if (!is.numeric(x) ||
      nrow(x) != length(y) ||
      length(y) != length(vi)) {
    stop("Incompatible dimensions of x, y, and vi.")
  }

  if (any(!is.finite(x)) ||
      any(!is.finite(y)) ||
      any(!is.finite(vi)) ||
      any(vi <= 0)) {
    stop("Inputs must be finite and vi must be positive.")
  }

  if (is.null(colnames(x))) {
    colnames(x) <- paste0("X", seq_len(p))
  }

  if (anyDuplicated(colnames(x))) {
    stop("Moderator names must be unique.")
  }

  # Resolve selection indicators
  if (is.logical(selected)) {

    if (length(selected) != p || anyNA(selected))
      stop("Invalid logical selection vector.")

    selected <- which(selected)

  } else if (is.character(selected)) {

    if (!all(selected %in% colnames(x)))
      stop("Unknown moderator names in 'selected'.")

    selected <- match(selected, colnames(x))

  } else if (is.numeric(selected)) {

    if (any(!is.finite(selected)) ||
        any(selected != floor(selected)) ||
        any(selected < 1 | selected > p))
      stop("Invalid moderator indices.")

  } else {
    stop("Invalid type for 'selected'.")
  }

  selected <- sort(unique(selected))

  # Refit without regularization
  fit <- metafor::rma(
    yi = y,
    vi = vi,
    mods = if (length(selected)) {
      x[, selected, drop = FALSE]
    } else {
      NULL
    },
    intercept = intercept,
    method = method,
    ...
  )

  # Store selection information
  fit$selected <- setNames(
    seq_len(p) %in% selected,
    colnames(x)
  )

  fit$selected_moderators <- colnames(x)[selected]

  fit
}

#' Post-LASSO Meta-Regression
#'
#' Fits a mixed-effects meta-regression model using moderators
#' selected by LASSO regularization. Moderator selection is performed
#' using either conventional LASSO regression or LASSO-regularized
#' meta-regression, followed by unpenalized meta-regression to
#' mitigate shrinkage bias.
#'
#' @inheritParams lrma
#' @param lasso Character string specifying the method used for
#'   moderator selection. Either `"lrma"` (default), which accounts
#'   for sampling variances and residual heterogeneity during
#'   moderator selection, or `"glmnet"`, which performs conventional
#'   LASSO regression.
#' @param lambda Either a nonnegative numeric value specifying the
#'   regularization strength, or `"min"` or `"1se"` to select the
#'   regularization parameter by cross-validation. Defaults to `"min"`.
#' @param folds Either an integer specifying the number of
#'   cross-validation folds or a vector of fold IDs.
#' @param method Character string specifying the heterogeneity
#'   estimator used in the unpenalized meta-regression.
#'   Defaults to `"REML"`.
#' @param tol Nonnegative numeric threshold. Moderator coefficients
#'   whose absolute magnitude exceeds this threshold are retained.
#'   Defaults to zero.
#' @param lasso_args Named list of additional arguments passed to
#'   the LASSO estimator.
#' @param ... Additional arguments passed to [metafor::rma()].
#'
#' @details
#' Post-LASSO estimation separates moderator selection from parameter
#' estimation. In the first step, LASSO regularization identifies
#' potentially relevant moderators. In the second step, an unpenalized
#' mixed-effects meta-regression model is fitted using only the
#' selected moderators.
#'
#' Removing the penalty in the second step mitigates shrinkage bias,
#' potentially at the expense of increased estimation variance.
#' If no moderators are selected, an intercept-only model is fitted
#' when an intercept is requested.
#'
#' Conventional statistical inference for the refitted model does
#' not account for uncertainty introduced by moderator selection.
#'
#' @return An object of class `"rma.uni"`, with the following
#'   additional elements:
#' \describe{
#'   \item{selected}{Named logical vector indicating which moderators
#'     were selected.}
#'   \item{selected_moderators}{Names of the selected moderators.}
#'   \item{lasso}{LASSO estimator used for moderator selection.}
#'   \item{lambda}{Regularization parameter used for selection.}
#'   \item{lasso_fit}{Fitted LASSO model or cross-validation object.}
#' }
#'
#' @references
#' Belloni, A., & Chernozhukov, V. (2013).
#' Least squares after model selection in high-dimensional sparse models.
#' Bernoulli, 19(2), 521-547.
#' \doi{10.3150/11-BEJ410}
#'
#' @seealso [lrma()], [cv.lrma()]
#' @export
plma <- function(x, ...) {
  UseMethod("plma")
}

#' @rdname plma
#' @method plma formula
#' @export
plma.formula <- function(formula,
                         data,
                         vi = "vi",
                         standardize = TRUE,
                         lasso = c("lrma", "glmnet"),
                         lambda = "min",
                         folds = 5,
                         method = "REML",
                         tol = 0,
                         lasso_args = list(),
                         ...) {

  cl <- match.call()

  data <- as.data.frame(data)

  if (!is.character(vi) || length(vi) != 1L ||
      !vi %in% names(data)) {
    stop("'vi' must identify a column in 'data'.")
  }

  v <- data[[vi]]
  data[[vi]] <- NULL

  mf <- stats::model.frame(
    formula,
    data = data,
    na.action = stats::na.fail
  )

  tt <- stats::terms(mf)
  y <- stats::model.response(mf)
  X <- stats::model.matrix(tt, mf)

  intercept <- attr(tt, "intercept") == 1L

  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]

  out <- plma.default(
    x = X,
    y = y,
    vi = v,
    standardize = standardize,
    intercept = intercept,
    lasso = lasso,
    lambda = lambda,
    folds = folds,
    method = method,
    tol = tol,
    lasso_args = lasso_args,
    ...
  )

  out$call <- cl
  out$selection_formula <- formula

  out
}

#' @rdname plma
#' @method plma default
#' @export
plma.default <- function(x,
                         y,
                         vi,
                         standardize = TRUE,
                         intercept = TRUE,
                         lasso = c("lrma", "glmnet"),
                         lambda = "min",
                         folds = 5,
                         method = "REML",
                         tol = 0,
                         lasso_args = list(),
                         ...) {

  cl <- match.call()
  lasso <- match.arg(lasso)

  x <- as.matrix(x)
  y <- as.numeric(y)
  vi <- as.numeric(vi)

  # Validate inputs -------------------------------------------------

  n <- length(y)
  p <- ncol(x)

  if (!is.numeric(x) ||
      nrow(x) != n ||
      length(vi) != n)
    stop("Incompatible dimensions of x, y, and vi.")

  if (any(!is.finite(x)) ||
      any(!is.finite(y)) ||
      any(!is.finite(vi)) ||
      any(vi <= 0))
    stop("Inputs must be finite and vi must be positive.")

  if (p < 1L)
    stop("At least one candidate moderator is required.")

  if (is.null(colnames(x)))
    colnames(x) <- paste0("X", seq_len(p))

  if (anyDuplicated(colnames(x)))
    stop("Moderator names must be unique.")

  if (length(tol) != 1L || !is.finite(tol) || tol < 0)
    stop("'tol' must be a nonnegative finite number.")

  if (!is.list(lasso_args))
    stop("'lasso_args' must be a list.")

  # Determine whether cross-validation is required -----------------

  if (is.character(lambda)) {

    lambda <- match.arg(lambda, c("min", "1se"))
    cross_validate <- TRUE

  } else {

    if (!is.numeric(lambda) ||
        length(lambda) != 1L ||
        !is.finite(lambda) ||
        lambda < 0)
      stop("Invalid value of 'lambda'.")

    cross_validate <- FALSE
  }

  # Construct cross-validation folds -------------------------------

  if (cross_validate) {

    if (!is.numeric(folds) ||
        any(!is.finite(folds)) ||
        any(folds != floor(folds)))
      stop("'folds' must contain finite integers.")

    if (length(folds) == 1L) {

      if (folds < 3L || folds > n)
        stop("The number of folds must be between 3 and n.")

      fold_id <- sample(
        rep(seq_len(folds), length.out = n)
      )

    } else {

      if (length(folds) != n)
        stop("Fold IDs must have length n.")

      fold_id <- match(folds, sort(unique(folds)))

      if (length(unique(fold_id)) < 3L)
        stop("At least three folds are required.")
    }
  }

  # Moderator selection --------------------------------------------

  if (lasso == "glmnet") {

    if (!requireNamespace("glmnet", quietly = TRUE)) {
      stop(
        "Package 'glmnet' is required when lasso = 'glmnet'.",
        call. = FALSE
      )
    }

    args <- list(
      x = x,
      y = y,
      alpha = 1,
      standardize = standardize,
      intercept = intercept
    )

    if (cross_validate) {

      args$foldid <- fold_id
      args$type.measure <- "mse"

      lasso_fit <- do.call(
        glmnet::cv.glmnet,
        utils::modifyList(lasso_args, args)
      )

      s <- paste0("lambda.", lambda)
      lambda_used <- lasso_fit[[s]]

    } else {

      args$lambda <- lambda

      lasso_fit <- do.call(
        glmnet::glmnet,
        utils::modifyList(lasso_args, args)
      )

      s <- lambda
      lambda_used <- lambda
    }

    b <- as.matrix(stats::coef(lasso_fit, s = s))

    # glmnet returns an intercept row even when intercept = FALSE
    b <- b[rownames(b) != "(Intercept)", 1L]

    # Align coefficients with the original moderator matrix
    b <- b[colnames(x)]

  } else {

    args <- list(
      x = x,
      y = y,
      vi = vi,
      standardize = standardize,
      intercept = intercept
    )

    if (cross_validate) {

      args$folds <- fold_id

      lasso_fit <- do.call(
        cv.lrma,
        utils::modifyList(lasso_args, args)
      )

      selected_fit <- switch(
        lambda,
        min = lasso_fit$fit,
        `1se` = lasso_fit$fit_1se
      )

    } else {

      args$lambda <- lambda

      lasso_fit <- do.call(
        lrma,
        utils::modifyList(lasso_args, args)
      )

      selected_fit <- lasso_fit
    }

    if (!is.null(selected_fit$convergence) &&
        selected_fit$convergence != 0L)
      warning("The LRMA selection model did not converge.")

    lambda_used <- selected_fit$lambda
    b <- selected_fit$coef

    if (intercept)
      b <- b[-1L]
  }

  # Identify selected moderators -----------------------------------

  if (length(b) != p || any(!is.finite(b)))
    stop("Invalid coefficients returned by the LASSO estimator.")

  selected <- setNames(abs(b) > tol, colnames(x))

  # Refit unpenalized meta-regression -------------------------------

  out <- refit_rma(
    x = x,
    y = y,
    vi = vi,
    selected = selected,
    intercept = intercept,
    method = method,
    ...
  )

  # Store information about moderator selection ---------------------

  out$lasso <- lasso
  out$lambda <- lambda_used
  out$lasso_fit <- lasso_fit
  out$call <- cl

  if (cross_validate)
    out$fold_id <- fold_id

  out
}
