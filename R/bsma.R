#' Best Subset Meta-Regression
#'
#' Fits a mixed-effects meta-regression model using best subset selection
#' of the moderator coefficients, which constrains the number of nonzero
#' moderator coefficients (the L0 pseudo-norm).
#'
#' @param x A k x m numeric matrix, where k is the number of effect
#' sizes and m is the number of moderators.
#' @param ... Additional arguments passed on to other functions.
#'
#' @details
#' Model parameters are estimated by minimizing the negative marginal
#' log-likelihood subject to a cardinality constraint on the moderator
#' coefficients. The intercept, when included, is not subject to this
#' constraint.
#'
#' Estimation proceeds using an alternating optimization algorithm.
#' Conditional on residual heterogeneity, the regression coefficients
#' are estimated by solving a weighted best subset regression problem.
#' Discrete first-order optimization with hard-thresholding is used to
#' obtain feasible starting solutions, which are subsequently refined
#' using branch-and-bound optimization. Conditional on the regression
#' coefficients, residual heterogeneity is updated using numerical
#' optimization. These steps are repeated until convergence.
#'
#' This approach extends the best subset selection framework of
#' Bertsimas, King, and Mazumder (2016) to mixed-effects meta-regression
#' by accounting for study-specific sampling variances and jointly
#' estimating residual between-study heterogeneity.
#'
#' Although branch-and-bound optimization can identify a globally
#' optimal subset conditional on residual heterogeneity, convergence
#' of the alternating optimization algorithm does not guarantee
#' global optimality of the joint solution.
#'
#' Unlike LASSO regularization, best subset selection does not shrink
#' retained moderator coefficients towards zero. This may reduce
#' estimation bias at the expense of increased estimation variance.
#' Conventional statistical inference following best subset selection
#' does not account for uncertainty introduced by moderator selection.
#'
#' The model assumes independent effect sizes with known sampling
#' variances. Use [cv.bsma()] to select the maximum subset size
#' based on cross-validated predictive performance.
#'
#' @return An object of class `"bsma"`, containing:
#' \describe{
#'   \item{coef}{Named numeric vector of regression coefficients
#'     on the original moderator scales.}
#'   \item{coef_std}{Named numeric vector of regression coefficients
#'     on the scales used during estimation.}
#'   \item{tau2}{Estimated residual between-study variance
#'     \eqn{\tau^2}.}
#'   \item{subset_size}{Maximum permitted number of nonzero
#'     moderator coefficients.}
#'   \item{selected}{Named logical vector indicating which
#'     moderators were retained in the model.}
#'   \item{fitted_values}{Fitted values based on the fixed effects.}
#'   \item{residuals}{Observed effect sizes minus fitted values.}
#'   \item{x}{Moderator matrix used to fit the model.}
#'   \item{y}{Numeric vector of observed effect sizes.}
#'   \item{vi}{Numeric vector of known sampling variances.}
#'   \item{standardize}{Logical indicating whether moderators
#'     were standardized before estimation.}
#'   \item{center}{Moderator centering values used in estimation.}
#'   \item{scale}{Moderator scaling values used in estimation.}
#'   \item{intercept}{Logical indicating whether an intercept
#'     was included in the model.}
#'   \item{objective}{Final value of the negative marginal
#'     log-likelihood, excluding additive constants.}
#'   \item{convergence}{Convergence code: 0 indicates successful
#'     convergence and 1 indicates that at least one convergence
#'     condition was not satisfied.}
#'   \item{iterations}{Number of outer optimization iterations.}
#'   \item{subset.complete}{Logical indicating whether all
#'     conditional branch-and-bound searches were completed
#'     within the specified computational limits.}
#'   \item{nodes}{Total number of branch-and-bound nodes visited
#'     during estimation.}
#'   \item{call}{Matched function call.}
#' }
#'
#' @references
#' Bertsimas, D., King, A., & Mazumder, R. (2016).
#' Best subset selection via a modern optimization lens.
#' The Annals of Statistics, 44(2), 813-852.
#' \doi{10.1214/15-AOS1388}
#'
#' @seealso [cv.bsma()], [lrma()], [cv.lrma()]
#' @export
#' @examples
#' data("curry")
#' df <- curry[, c("d", "vi", "sex", "age", "donorcode")]
#' res <- bsma(d ~ ., data = df, subset_size = 2)
#' coef(res)
bsma <- function(x, ...) UseMethod("bsma")

#' @rdname bsma
#' @param formula A two-sided formula specifying the effect-size
#' outcome and moderator variables, for example
#' `yi ~ age + dose + duration`. An intercept is included by default
#' and can be omitted using `0` or `-1` in the formula, e.g.,
#' `yi ~ 0 + age + dose`.
#' @param data A data frame containing the variables specified in
#' `formula` and the sampling variances.
#' @param vi Either a numeric vector of known sampling variances, or,
#' for the formula method, a character string identifying the
#' sampling-variance variable in `data`. Sampling variances must
#' be strictly positive.
#' @param standardize Logical. If `TRUE` (default), moderator
#' variables are standardized before fitting. Parameter estimates
#' are subsequently transformed back to their original scales.
#' Standardization may improve the numerical stability of the
#' optimization algorithm, but does not affect the solution. The intercept is
#' never standardized or subject to subset selection.
#' @param subset_size Atomic integer, specifying the maximum number of nonzero
#' moderator coefficients. For categorical moderators, the constraint applies to
#' individual regression coefficients rather than entire model terms. Use
#' [cv.bsma()] to select `subset_size` by cross-validation.
#' @method bsma formula
#' @export
bsma.formula <- function(formula, data, vi = "vi", standardize = TRUE,
                         subset_size, ...) {
  cl <- match.call()
  stopifnot(is.character(vi), length(vi)==1L, vi %in% names(data))
  v <- data[[vi]]
  data[[vi]] <- NULL
  mf <- stats::model.frame(formula, data, na.action = stats::na.fail)
  tt <- stats::terms(mf)
  X <- stats::model.matrix(tt, mf)
  int <- attr(tt, "intercept") == 1L
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  ans <- bsma.default(X, stats::model.response(mf), v, standardize,
                      int, subset_size, ...)
  ans$call <- cl
  ans$formula <- formula
  ans
}

#' @rdname bsma
#' @param y A numeric vector of k observed effect sizes.
#' @param intercept Logical. Whether to include an intercept in
#' the model. Defaults to `TRUE`. The intercept is not subject
#' to the cardinality constraint and does not count towards
#' `subset_size`.
#' @param tau2_start Starting value for residual between-study
#' heterogeneity, \eqn{\tau^2}. Must be a nonnegative finite
#' numeric value. If `NULL`, a data-derived starting value is used.
#' @param beta_start Numeric vector of starting values for the
#' regression coefficients on the original moderator scales,
#' including the intercept as the first element when present.
#' If `NULL`, starting values are determined from the data.
#' Starting values are used to initialize the optimization
#' algorithm and may influence computational efficiency.
#' @param control A list of settings for numerical optimization:
#' \describe{
#'   \item{maxit}{Maximum number of outer optimization iterations,
#'     alternating between estimating the regression coefficients
#'     and residual heterogeneity. Default is 200.}
#'   \item{tol}{Numerical tolerance used to assess convergence
#'     of the outer optimization algorithm. Default is `1e-7`.}
#'   \item{max_nodes}{Maximum number of branch-and-bound nodes
#'     visited per conditional best subset optimization.
#'     Increasing this value allows a more extensive search
#'     at the expense of computational time. If this limit is
#'     reached before completing the search, the best feasible
#'     solution found so far is retained. Default is `1e6`.}
#'   \item{tau2.upper}{Optional nonnegative upper bound for
#'     the numerical optimization of residual heterogeneity,
#'     \eqn{\tau^2}. If `NULL`, an upper bound is determined
#'     from the data.}
#'   \item{tau2.grid}{Number of grid points used to locate
#'     candidate minima of the negative marginal log-likelihood
#'     with respect to residual heterogeneity. Increasing this
#'     value may improve the accuracy of the numerical search
#'     at the expense of computational time. Default is 32.}
#' }
#' @method bsma default
#' @export
bsma.default <- function(x, y, vi, standardize = TRUE, intercept = TRUE,
                         subset_size, tau2_start = NULL, beta_start = NULL,
                         control = list(), ...) {
  cl <- match.call()
  x <- as.matrix(x); y <- as.numeric(y); vi <- as.numeric(vi)
  n <- length(y); p <- ncol(x)
  stopifnot(is.numeric(x), n >= 2L, nrow(x)==n, length(vi)==n,
            all(is.finite(x)), all(is.finite(y)), all(is.finite(vi)), all(vi>0),
            length(subset_size)==1L, is.finite(subset_size),
            subset_size==floor(subset_size), subset_size>=0, subset_size<=p,
            is.logical(intercept), length(intercept)==1L, !is.na(intercept),
            is.logical(standardize), length(standardize)==1L, !is.na(standardize))
  if(is.null(colnames(x))) colnames(x) <- paste0("X", seq_len(p))
  if(anyDuplicated(colnames(x))) stop("Duplicate moderator names")
  ctrl <- utils::modifyList(list(maxit=200L,tol=1e-7,max_nodes=1e6,
                                tau2.upper=NULL,tau2.grid=32L), control)
  stopifnot(ctrl$maxit>=1, ctrl$maxit==floor(ctrl$maxit), ctrl$tol>0,
            ctrl$max_nodes>=1, ctrl$tau2.grid>=2)
  center <- rep(0,p); scale <- rep(1,p)
  if(standardize && p>0L){
    if(intercept) center <- colMeans(x)
    scale <- apply(x,2,stats::sd)
    if(any(!is.finite(scale) | scale==0)) stop("Constant moderator")
  }
  X <- x
  if(p>0L) X <- sweep(sweep(x,2,center,"-"),2,scale,"/")
  tau <- if(is.null(tau2_start)) max(stats::var(y)-mean(vi),1e-8) else tau2_start
  stopifnot(length(tau)==1L,is.finite(tau),tau>=0)
  # Above max squared residual of a fixed coefficient vector the conditional
  # variance objective is increasing. Default bound is updated each iteration.
  b <- rep(0,p)
  if(!is.null(beta_start)){
    stopifnot(length(beta_start)==p+as.integer(intercept),all(is.finite(beta_start)))
    b <- tail(beta_start,p)*scale
  }
  upper <- ctrl$tau2.upper
  if(!is.null(upper)) {stopifnot(length(upper)==1L,is.finite(upper),upper>0);tau<-min(tau,upper)}
  objective <- function(t,r) sum(log(vi+t)+r^2/(vi+t))/2
  update_tau <- function(r,t){
    hi <- if(is.null(upper)) max(t,max(r^2),1e-8) else upper
    # Search on log1p scale, refining each grid-local minimum.
    v0 <- min(vi)
    grid <- v0*expm1(seq(0,log1p(hi/v0),length.out=ctrl$tau2.grid+1L))
    grid <- sort(unique(c(0,grid,hi,t)))
    val <- vapply(grid,objective,numeric(1),r=r)
    cand <- grid; scores <- val
    for(j in seq_len(length(grid)-1L)){
      if(val[j]<=val[max(1,j-1L)] || val[j+1L]<=val[min(length(grid),j+2L)]){
        opt <- stats::optimize(objective,c(grid[j],grid[j+1L]),r=r,tol=ctrl$tol)
        cand <- c(cand,opt$minimum); scores <- c(scores,opt$objective)
      }
    }
    cand[which.min(scores)]
  }
  prev <- Inf; converged <- FALSE; nodes <- 0; complete <- TRUE
  for(it in seq_len(ctrl$maxit)){
    fit <- subset_wls_cpp(X,y,1/(vi+tau),subset_size,intercept,b,ctrl$max_nodes)
    nodes <- nodes+fit$nodes; complete <- complete && fit$complete
    b <- as.numeric(fit$beta); a <- fit$intercept
    r <- y-a-drop(X%*%b)
    newtau <- update_tau(r,tau)
    obj <- objective(newtau,r)
    if(is.finite(prev) && abs(prev-obj)<=ctrl$tol*(1+abs(prev)) &&
       abs(newtau-tau)<=ctrl$tol*(1+tau)) {tau<-newtau;converged<-TRUE;break}
    prev <- obj; tau <- newtau
  }
  original <- b/scale
  nm <- colnames(x)
  coef <- setNames(original,nm); coef_std <- setNames(b,nm)
  if(intercept){coef<-c(Intercept=a-sum(center*original),coef);coef_std<-c(Intercept=a,coef_std)}
  structure(list(coef=coef,coef_std=coef_std,tau2=tau,subset_size=subset_size,
    selected=setNames(b!=0,nm),fitted_values=y-r,residuals=r,x=x,y=y,vi=vi,
    standardize=standardize,center=center,scale=scale,intercept=intercept,
    objective=obj,convergence=as.integer(!(converged && complete)),
    iterations=it,subset.complete=complete,nodes=nodes,call=cl),class="bsma")
}

#' @export
coef.bsma <- function(object, ...) object$coef
#' @export
predict.bsma <- function(object, newdata=NULL, ...) {
  if(is.null(newdata)) return(object$fitted_values)
  X <- as.matrix(newdata)
  if(!is.numeric(X) || ncol(X)!=ncol(object$x)) stop("Supply numeric moderator design matrix")
  if(!is.null(colnames(X))){
    if(!setequal(colnames(X),colnames(object$x))) stop("Moderator names differ")
    X <- X[,colnames(object$x),drop=FALSE]
  }
  b <- object$coef
  if(object$intercept) unname(b[1])+drop(X%*%b[-1]) else drop(X%*%b)
}

#' Cross-Validation for Best Subset Meta-Regression
#'
#' Performs k-fold cross-validation for mixed-effects meta-regression
#' with best subset selection using [bsma()]. The maximum number of
#' retained moderator coefficients is selected based on out-of-sample
#' prediction error.
#'
#' @inheritParams bsma
#' @param subset_sequence Integer vector of candidate subset sizes.
#'   If NULL, evaluates all subset sizes from zero to the maximum
#'   feasible size given the training fold sample sizes.
#' @param folds Either an integer specifying the number of folds,
#'   or an integer vector of fold IDs for each observation.
#'   Defaults to 5.
#' @param metric Cross-validation loss function. Either
#'   `"weighted_mse"` (default) or `"mse"`.
#' @details
#' For each candidate subset size, the model is fitted to all but
#' one fold and evaluated on the held-out observations.
#' This procedure is repeated for every fold.
#'
#' Moderator standardization is performed separately within each
#' training fold to prevent information leakage.
#'
#' Predictive performance is evaluated using either ordinary mean
#' squared error or inverse-sampling-variance-weighted mean squared
#' error, with weights given by \eqn{1/v_i}.
#' Predictions are based exclusively on the fixed effects.
#'
#' Two solutions are retained:
#' \describe{
#'   \item{Minimum-error rule}{The subset size minimizing mean
#'     cross-validated prediction error.}
#'   \item{One-standard-error rule}{The smallest subset size whose
#'     mean prediction error is within one standard error of the
#'     minimum.}
#' }
#'
#' @return An object of class `"cv.bsma"`, containing:
#' \describe{
#'   \item{subset_min}{Subset size minimizing cross-validation error.}
#'   \item{subset_1se}{Smallest subset size within one standard
#'     error of the minimum.}
#'   \item{cv_results}{Data frame containing candidate subset sizes,
#'     mean cross-validation errors, standard errors, and the number
#'     of successful folds.}
#'   \item{fold_id}{Vector of cross-validation fold IDs.}
#'   \item{fold_errors}{Matrix of fold-specific prediction errors.}
#'   \item{fold_convergence}{Matrix of fold-specific convergence codes.}
#'   \item{metric}{Cross-validation loss function.}
#'   \item{fit}{A `"bsma"` object fitted to the complete dataset
#'     using `subset_min`.}
#'   \item{fit_1se}{A `"bsma"` object fitted to the complete dataset
#'     using `subset_1se`.}
#'   \item{call}{Matched function call.}
#' }
#' @seealso [bsma()]
#' @examples
#' data("curry")
#' df <- data.frame(curry[, c("d", "vi")],
#' model.matrix(d ~ sex + age + donorcode, data = curry)[, -1])
#'
#' res_cv <- cv.bsma(
#' d ~ sex + age + donorcodeTypical,
#' data = df,
#' vi = "vi",
#' standardize = TRUE,
#' folds = 5
#' )
#'
#'
#' @export
cv.bsma <- function(x, ...) {
  UseMethod("cv.bsma")
}


#' @rdname cv.bsma
#' @export
cv.bsma.formula <- function(formula,
                            data,
                            vi = "vi",
                            subset_sequence = NULL,
                            folds = 5,
                            metric = c("weighted_mse", "mse"),
                            standardize = TRUE,
                            ...) {

  cl <- match.call()

  data <- as.data.frame(data)

  if (!is.character(vi) || length(vi) != 1L ||
      !vi %in% names(data)) {
    stop("'vi' must identify a column in 'data'.")
  }

  v <- data[[vi]]
  vi_column <- vi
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

  contrasts <- attr(X, "contrasts")

  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]

  out <- cv.bsma.default(
    x = X,
    y = y,
    vi = v,
    standardize = standardize,
    intercept = intercept,
    subset_sequence = subset_sequence,
    folds = folds,
    metric = metric,
    ...
  )

  out$formula <- formula
  out$terms <- tt
  out$contrasts <- contrasts
  out$xlevels <- stats::.getXlevels(tt, mf)
  out$vi_column <- vi_column
  out$call <- cl

  out
}


#' @rdname cv.bsma
#' @export
cv.bsma.default <- function(x,
                            y,
                            vi,
                            standardize = TRUE,
                            intercept = TRUE,
                            subset_sequence = NULL,
                            folds = 5,
                            metric = c("weighted_mse", "mse"),
                            ...) {

  cl <- match.call()
  metric <- match.arg(metric)

  x <- as.matrix(x)
  y <- as.numeric(y)
  vi <- as.numeric(vi)

  n <- length(y)
  p <- ncol(x)

  # Validate input --------------------------------------------------

  if (!is.numeric(x) || nrow(x) != n || length(vi) != n)
    stop("Incompatible dimensions of x, y, and vi.")

  if (any(!is.finite(x)) ||
      any(!is.finite(y)) ||
      any(!is.finite(vi)) ||
      any(vi <= 0))
    stop("Inputs must be finite and vi must be positive.")

  if (n < 3L)
    stop("At least three observations are required.")

  if (is.null(colnames(x)))
    colnames(x) <- paste0("X", seq_len(p))

  if (anyDuplicated(colnames(x)))
    stop("Moderator names must be unique.")

  # Construct cross-validation folds --------------------------------

  if (!is.numeric(folds) ||
      any(!is.finite(folds)) ||
      any(folds != floor(folds)))
    stop("'folds' must contain finite integers.")

  if (length(folds) == 1L) {

    k <- as.integer(folds)

    if (k < 2L || k > n)
      stop("The number of folds must be between 2 and n.")

    fold_id <- sample(rep(seq_len(k), length.out = n))

  } else {

    if (length(folds) != n)
      stop("Fold IDs must have length n.")

    fold_id <- match(folds, sort(unique(folds)))
    k <- length(unique(fold_id))

    if (k < 2L)
      stop("At least two distinct folds are required.")
  }

  # Determine feasible subset sizes ---------------------------------

  min_train <- n - max(tabulate(fold_id, nbins = k))

  # Require at least one residual degree of freedom
  max_subset <- min(
    p,
    min_train - as.integer(intercept) - 1L
  )

  if (min_train < 2L || max_subset < 0L)
    stop("Training folds are too small.")

  if (is.null(subset_sequence)) {

    subset_sequence <- seq.int(0L, max_subset)

  } else {

    if (!is.numeric(subset_sequence) ||
        any(!is.finite(subset_sequence)) ||
        any(subset_sequence != floor(subset_sequence)) ||
        any(subset_sequence < 0) ||
        any(subset_sequence > max_subset))
      stop("Invalid or infeasible subset sizes.")

    subset_sequence <- sort(unique(subset_sequence))
  }

  if (!length(subset_sequence))
    stop("No candidate subset sizes supplied.")

  ns <- length(subset_sequence)

  # Storage ---------------------------------------------------------

  fold_errors <- matrix(
    NA_real_,
    nrow = k,
    ncol = ns,
    dimnames = list(
      paste0("Fold", seq_len(k)),
      subset_sequence
    )
  )

  fold_convergence <- matrix(
    NA_integer_,
    nrow = k,
    ncol = ns,
    dimnames = dimnames(fold_errors)
  )

  # Cross-validation ------------------------------------------------

  for (i in seq_len(k)) {

    train <- fold_id != i
    test <- !train

    x_train <- x[train, , drop = FALSE]
    x_test <- x[test, , drop = FALSE]

    y_train <- y[train]
    y_test <- y[test]

    vi_train <- vi[train]
    vi_test <- vi[test]

    for (j in seq_along(subset_sequence)) {

      s <- subset_sequence[j]

      fit <- tryCatch(
        bsma(
          x = x_train,
          y = y_train,
          vi = vi_train,
          standardize = standardize,
          intercept = intercept,
          subset_size = s,
          ...
        ),
        error = function(e) {
          warning(
            sprintf(
              "Fold %d, subset size %d: %s",
              i, s, conditionMessage(e)
            ),
            call. = FALSE
          )
          NULL
        }
      )

      if (is.null(fit))
        next

      fold_convergence[i, j] <- fit$convergence

      # Do not silently use nonconverged solutions
      if (fit$convergence != 0L)
        next

      pred <- predict(fit, newdata = x_test)

      if (length(pred) != length(y_test) ||
          any(!is.finite(pred)))
        next

      squared_error <- (y_test - pred)^2

      fold_errors[i, j] <- switch(
        metric,
        weighted_mse = stats::weighted.mean(
          squared_error,
          w = 1 / vi_test
        ),
        mse = mean(squared_error)
      )
    }
  }

  # Summarize cross-validation errors -------------------------------

  n_success <- colSums(is.finite(fold_errors))

  error_mean <- colMeans(fold_errors, na.rm = TRUE)

  error_se <- apply(
    fold_errors,
    2L,
    stats::sd,
    na.rm = TRUE
  ) / sqrt(n_success)

  # Require all folds to succeed for a candidate to be eligible
  eligible <- n_success == k & is.finite(error_mean)

  error_mean[!eligible] <- NA_real_
  error_se[!eligible] <- NA_real_

  if (!any(eligible))
    stop("No subset size was successfully evaluated in all folds.")

  if (any(!eligible))
    warning(
      "Some subset sizes were excluded due to failed CV fits.",
      call. = FALSE
    )

  cv_results <- data.frame(
    subset_size = subset_sequence,
    error_mean = error_mean,
    error_se = error_se,
    n_success = n_success
  )

  # Minimum-error rule ----------------------------------------------

  idx_min <- which.min(error_mean)
  subset_min <- subset_sequence[idx_min]

  # One-standard-error rule -----------------------------------------

  threshold <- error_mean[idx_min] + error_se[idx_min]

  subset_1se <- min(
    subset_sequence[
      eligible & error_mean <= threshold
    ]
  )

  # Refit selected models to the complete dataset -------------------

  fit <- bsma(
    x = x,
    y = y,
    vi = vi,
    standardize = standardize,
    intercept = intercept,
    subset_size = subset_min,
    ...
  )

  fit_1se <- if (subset_1se == subset_min) {

    fit

  } else {

    bsma(
      x = x,
      y = y,
      vi = vi,
      standardize = standardize,
      intercept = intercept,
      subset_size = subset_1se,
      ...
    )
  }

  if (fit$convergence != 0L || fit_1se$convergence != 0L)
    warning("At least one final model did not converge.",
            call. = FALSE)

  structure(
    list(
      subset_min = subset_min,
      subset_1se = subset_1se,
      cv_results = cv_results,
      fold_id = fold_id,
      fold_errors = fold_errors,
      fold_convergence = fold_convergence,
      metric = metric,
      fit = fit,
      fit_1se = fit_1se,
      call = cl
    ),
    class = "cv.bsma"
  )
}

#' @export
predict.cv.bsma <- function(object,
                            newdata = NULL,
                            subset_size = c("min", "1se"),
                            ...) {

  subset_size <- match.arg(subset_size)

  fit <- switch(
    subset_size,
    min = object$fit,
    `1se` = object$fit_1se
  )

  # Reconstruct the design matrix for formula-based models
  if (!is.null(newdata) &&
      is.data.frame(newdata) &&
      !is.null(object$terms)) {

    tt <- stats::delete.response(object$terms)

    mf <- stats::model.frame(
      tt,
      data = newdata,
      xlev = object$xlevels,
      na.action = stats::na.fail
    )

    X <- stats::model.matrix(
      tt,
      data = mf,
      contrasts.arg = object$contrasts
    )

    newdata <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  }

  predict(fit, newdata = newdata, ...)
}


#' @export
coef.cv.bsma <- function(object,
                         subset_size = c("min", "1se"),
                         ...) {

  subset_size <- match.arg(subset_size)

  switch(
    subset_size,
    min = coef(object$fit),
    `1se` = coef(object$fit_1se)
  )
}

#' @export
plot.cv.bsma <- function(x, ...) {

  cv <- x$cv_results

  keep <- is.finite(cv$error_mean) &
    is.finite(cv$error_se)

  cv <- cv[keep, , drop = FALSE]

  plot(
    cv$subset_size,
    cv$error_mean,
    type = "n",
    xaxt = "n",
    xlab = "Subset size",
    ylab = "Cross-validated prediction error",
    ylim = range(
      cv$error_mean - cv$error_se,
      cv$error_mean + cv$error_se,
      na.rm = TRUE
    ),
    ...
  )

  graphics::axis(
    side = 1,
    at = seq(min(cv$subset_size), max(cv$subset_size), by = 1)
  )

  arrows(
    x0 = cv$subset_size,
    y0 = cv$error_mean - cv$error_se,
    x1 = cv$subset_size,
    y1 = cv$error_mean + cv$error_se,
    angle = 90,
    code = 3,
    length = .04,
    col = "red"
  )

  lines(cv$subset_size, cv$error_mean)
  points(cv$subset_size, cv$error_mean, pch = 19)

  abline(v = x$subset_min, lty = 2)
  abline(v = x$subset_1se, lty = 3)

  legend(
    "topright",
    legend = c("Minimum error", "1SE rule"),
    lty = c(2, 3),
    bty = "n"
  )

  invisible(x)
}

#' @method print cv.bsma
#' @export
print.cv.bsma <- function(x, ...) {

  cat("K-fold cross-validation for best subset meta-regression\n\n")

  cat("Number of folds:", length(unique(x$fold_id)), "\n")
  cat("CV criterion:   ", x$metric, "\n")
  cat("subset_min:     ", x$subset_min, "\n")
  cat("subset_1se:     ", x$subset_1se, "\n")

  invisible(x)
}


#' @method print bsma
#' @export
print.bsma <- function(x, ...) {

  cat("Best subset meta-regression\n\n")

  cat("Maximum subset size:", x$subset_size, "\n")
  cat("Selected moderators:", sum(x$selected), "\n")
  cat("tau^2:              ", signif(x$tau2, 5), "\n")

  cat("\nCoefficients:\n")
  print(x$coef)

  if (x$convergence != 0L) {
    cat("\nOptimizer convergence code:", x$convergence, "\n")
  }

  if (!isTRUE(x$subset.complete)) {
    cat("Branch-and-bound search did not complete.\n")
  }

  invisible(x)
}
