# ---------------------------------------------------------------------------
# Internal helpers for nonprob_mc()
# ---------------------------------------------------------------------------

#' The mc() term of a formula
#'
#' @return The \code{mc(variable, matrix)} call; its second element is the
#'   variable and its third, when present, the misclassification matrix.
#' @keywords internal
.mc_call <- function(formula) {
  found <- NULL
  walk <- function(node) {
    if (is.call(node)) {
      op <- deparse(node[[1]])
      if (op == "mc") {
        found <<- node
        return(invisible(NULL))
      }
      for (i in seq_along(node)[-1]) walk(node[[i]])
    }
    invisible(NULL)
  }
  walk(formula[[3]])
  # mc_parse_formula() rejects such a formula first
  if (is.null(found))
    stop("'outcome' must contain exactly one mc() term, ", # nocov
         "e.g. y ~ mc(z, Pi) + x1.")                       # nocov
  found
}

#' Name of the variable inside the mc() term of a formula
#' @keywords internal
.mc_variable_name <- function(formula) deparse(.mc_call(formula)[[2]])

#' Design matrix in mcglm coefficient order: (z dummies, x)
#'
#' For K = 2 the proxy enters as a single column; for K > 2 as K - 1
#' dummies with baseline 0, matching the (gamma, alpha) coefficient
#' layout of \code{mcglm}.
#' @keywords internal
.build_xi <- function(z, x, K) {
  if (K == 2L) return(cbind(z, x))
  n <- length(z)
  d <- matrix(0, n, K - 1L)
  for (k in seq_len(K - 1L)) d[, k] <- as.numeric(z == k)
  cbind(d, x)
}

#' Outcome-model component of the mass-imputation variance
#'
#' Method-specific linearization \eqn{G_P^\top V_\psi G_P}, where
#' \eqn{V_\psi} is the coefficient covariance returned by
#' \code{mismeasured}'s \code{vcov.mcglm()} method and \eqn{G_P} is the
#' design-weighted mean of \eqn{\dot\mu\,\xi} over the probability sample.
#' The fitted covariance accounts for any frequency weights supplied to
#' \code{mcglm}.
#' @keywords internal
.var_nonprob_mc <- function(model_fitted, mc_method, parts_rand,
                            svydesign, family_outcome) {
  V_psi <- stats::vcov(model_fitted, method = mc_method)

  xi_rand <- .build_xi(parts_rand$z_hat, parts_rand$x, model_fitted$K)
  psi     <- coef(model_fitted, method = mc_method)
  eta     <- as.numeric(xi_rand %*% psi)

  fam   <- switch(family_outcome,
                  gaussian = gaussian(),
                  binomial = binomial(),
                  poisson  = poisson())
  w     <- weights(svydesign)
  G_P   <- colSums(w * fam$mu.eta(eta) * xi_rand) / sum(w)

  as.numeric(t(G_P) %*% V_psi %*% G_P)
}

#' Outcome-model variance component with known population totals
#'
#' Same linearization as \code{.var_nonprob_mc()}, but the probability
#' sample is replaced by the known regressor means
#' \eqn{\bar\xi_N = \mathrm{pop\_totals}/N}, so
#' \eqn{G_P = \dot\mu(\hat\psi^\top \bar\xi_N)\, \bar\xi_N}. The totals
#' are treated as known constants (no design-based component).
#' @keywords internal
.var_nonprob_mc_totals <- function(model_fitted, mc_method, xi_bar,
                                   family_outcome) {
  V_psi <- stats::vcov(model_fitted, method = mc_method)
  psi   <- coef(model_fitted, method = mc_method)
  fam   <- switch(family_outcome,
                  gaussian = gaussian(),
                  binomial = binomial(),
                  poisson  = poisson())
  G_P <- as.numeric(fam$mu.eta(sum(xi_bar * psi))) * xi_bar
  as.numeric(t(G_P) %*% V_psi %*% G_P)
}

#' Recode and summarize a validation sample
#'
#' Turns the user-facing \code{validation} list of \code{nonprob_mc()}
#' into the list expected by \code{mcglm()}'s \code{validation} argument,
#' recoding factor/character categories against the training levels of
#' the \code{mc()} variable (they are passed on as those labels, which
#' \code{mcglm()} matches by label) and checking an internal
#' \code{index} against the rows of \code{data}. Also returns
#' the empirical misclassification matrix \eqn{\hat\Pi} (rows: proxy,
#' columns: true) and prevalence \eqn{\hat\pi} estimated from the
#' validation sample, which are the plug-in probabilities the
#' corrected-score variance of Theorems on external/internal validation
#' refers to.
#' @keywords internal
.prepare_validation <- function(validation, z_levels, K, mc_var,
                                z_hat_nons) {
  if (!is.list(validation) || is.null(names(validation)) ||
      any(names(validation) == "") ||
      !all(names(validation) %in% c("z", "z_hat", "index")) ||
      is.null(validation[["z"]]) ||
      is.null(validation[["z_hat"]]) == is.null(validation[["index"]]))
    stop("`validation` must be a list with elements `z` and `z_hat` ",
         "(external validation sample) or `z` and `index` (internal ",
         "validation subsample: row numbers of `data`).")

  recode <- function(v, what) {
    if (is.factor(v) || is.character(v)) {
      if (is.null(z_levels))
        stop("validation$", what, " is a factor/character but '", mc_var,
             "' is integer-coded in 'data'; code them identically.")
      idx <- match(as.character(v), z_levels)
      if (anyNA(idx))
        stop("validation$", what, " has level(s) ",
             paste0("'", unique(as.character(v)[is.na(idx)]), "'",
                    collapse = ", "),
             " not among the levels of '", mc_var, "' in 'data' (",
             paste(z_levels, collapse = ", "), ").")
      idx - 1L
    } else {
      if (!is.null(z_levels))
        stop("validation$", what, " is integer-coded but '", mc_var,
             "' is a factor/character in 'data'; code them identically.")
      if (!is.numeric(v) || !is.null(dim(v)) || anyNA(v) ||
          any(v != round(v)) || any(v < 0 | v >= K))
        stop("validation$", what, " must contain integer codes ",
             "0, ..., K-1 (K = ", K, ").")
      as.integer(v)
    }
  }

  # exact [[ ]] access: `$` partial-matches, so a list without `z` but
  # with `z_hat` would silently use the proxy as the true category
  z   <- recode(validation[["z"]], "z")
  n_v <- length(z)
  if (n_v < 2L)
    stop("`validation` must contain at least two observations.")

  if (!is.null(validation[["index"]])) {
    index <- validation[["index"]]
    if (!is.numeric(index) || !is.null(dim(index)) || length(index) != n_v ||
        anyNA(index) || any(index != round(index)) ||
        any(index < 1 | index > length(z_hat_nons)) || anyDuplicated(index))
      stop("validation$index must contain distinct row numbers of 'data', ",
           "one per element of validation$z.")
    index <- as.integer(index)
    z_hat <- z_hat_nons[index]
    type  <- "internal"
  } else {
    z_hat <- recode(validation[["z_hat"]], "z_hat")
    if (length(z_hat) != n_v)
      stop("validation$z and validation$z_hat must have the same length.")
    index <- NULL
    type  <- "external"
  }

  # counts[j, l] = #{proxy = j - 1, true = l - 1}
  counts <- matrix(tabulate(z_hat + 1L + K * z, nbins = K * K), K, K)
  n_true <- colSums(counts)
  if (any(n_true == 0)) {
    labs <- if (is.null(z_levels)) seq_len(K) - 1L else z_levels
    stop("Every true category of '", mc_var, "' must occur in ",
         "validation$z; missing: ",
         paste(labs[n_true == 0], collapse = ", "), ".")
  }
  Pi_hat <- sweep(counts, 2, n_true, "/")
  pi_hat <- n_true / n_v
  if (!is.null(z_levels)) {
    dimnames(Pi_hat) <- list(z_levels, z_levels)
    names(pi_hat)    <- z_levels
  }

  # mismeasured (>= 0.8.0) matches validation categories by label: the
  # factor levels of the mc() variable, or "0", ..., "K-1" for integer codes
  lab <- function(v) if (is.null(z_levels)) v else z_levels[v + 1L]
  list(mcglm = if (type == "internal") list(z = lab(z), index = index)
               else list(z = lab(z), z_hat = lab(z_hat)),
       type  = type,
       n     = n_v,
       Pi    = Pi_hat,
       pi_z  = if (K == 2L) unname(pi_hat[2L]) else pi_hat,
       counts = counts)
}
