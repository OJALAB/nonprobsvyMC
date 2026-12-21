#' Resample a validation sample along with the non-probability sample
#'
#' The resampling of \code{mismeasured}'s replicate variances
#' (\code{control_mc(variance = "bootstrap")}): an internal audit's units
#' travel with their rows of \code{data} (every copy of an audited row is
#' audited in the replicate); an external audit is resampled within its
#' strata (the proxy or user strata), with a Poisson size when it was drawn
#' by Poisson sampling.
#'
#' @param val An \code{"mc_validation"} object
#'   (\code{mismeasured::validation_sample()}).
#' @param idx Resampled row numbers of the non-probability sample.
#' @return The validation sample of the replicate, an
#'   \code{"mc_validation"} object.
#' @keywords internal
.resample_validation <- function(val, idx) {
  strata <- function(pick) if (val$strata_type == "z_hat") "z_hat"
                           else val$strata[pick]
  if (val$type == "internal") {
    pos <- which(idx %in% val$index)
    src <- match(idx[pos], val$index)
    return(mismeasured::validation_sample(
      val$z[src], index = pos, weights = val$weights[src],
      strata = strata(src), estimator = val$estimator,
      N_strata = val$N_strata))
  }
  groups <- switch(val$strata_type, z_hat = val$z_hat, user = val$strata,
                   none = rep(1L, val$n))
  poisson <- identical(val$sampling, "poisson")
  pick <- unlist(lapply(split(seq_len(val$n), groups), function(g) {
    m <- if (poisson) max(2L, stats::rpois(1L, length(g))) else length(g)
    g[sample.int(length(g), m, replace = TRUE)]
  }), use.names = FALSE)
  mismeasured::validation_sample(
    val$z[pick], val$z_hat[pick], weights = val$weights[pick],
    strata = strata(pick), estimator = val$estimator, N = val$N,
    N_strata = val$N_strata,
    data = if (is.null(val$data)) NULL else val$data[pick, , drop = FALSE],
    sampling = if (poisson) "poisson" else "fixed")
}

#' Bootstrap variance of the mass imputation estimator
#'
#' Each replicate resamples the non-probability sample (rows with
#' replacement; a row with frequency weight \eqn{w} counts as \eqn{w}
#' units) and the validation sample (\code{.resample_validation()}),
#' keeps known misclassification probabilities fixed (row-wise ones travel
#' with their rows), and refits \code{mcglm()}, which re-estimates whatever
#' it estimated in the fit: the probabilities from the audit, the
#' prevalence by EM, the prevalence and misclassification models.
#' The variance is the sum of two independent parts, as in the analytic
#' variance:
#' \itemize{
#'   \item \code{var_nonprob}, the variance of the replicate estimates with
#'     the probability sample's weights held fixed;
#'   \item \code{var_prob}, the replicate variance of the probability-sample
#'     mean of the fitted predictions (\code{survey::as.svrepdesign()} with
#'     \code{rep_type}; zero with population totals).
#' }
#' When the replicate design has \code{num_boot} replicates whose variance
#' is their plain sample variance (\code{rep_type = "subbootstrap"}), the
#' \code{b}-th non-probability replicate is paired with the \code{b}-th
#' design replicate to give replicate estimates of the whole estimator, for
#' percentile intervals (\code{confint()}).
#'
#' @param mc_call The \code{mcglm()} call of the fit, evaluated in
#'   \code{env}.
#' @param env The environment of the fit (the frame of \code{nonprob_mc()}).
#' @param mc_method The correction whose predictions are imputed.
#' @param mc_control The \code{control_mc()} of the fit or \code{NULL}.
#' @param val The validation sample as passed to \code{mcglm()} (a list or
#'   an \code{"mc_validation"} object) or \code{NULL}.
#' @param K Number of categories of the mismeasured variable.
#' @param svydesign The probability sample with the fitted predictions
#'   \code{.y_mc_hat}, or \code{NULL} with population totals.
#' @param xi_bar Population means of the regressors (totals path).
#' @param family_outcome Outcome family name.
#' @param control_inference \code{nonprobsvy::control_inf()}: uses
#'   \code{num_boot}, \code{rep_type} and \code{cores}.
#' @param verbose Print progress messages.
#' @return A list with \code{var_nonprob}, \code{var_prob}, \code{sample}
#'   (replicate estimates of the whole estimator or \code{NULL}), \code{B}
#'   and \code{failed}.
#' @keywords internal
.boot_mc <- function(mc_call, env, mc_method, mc_control, val, K,
                     svydesign, xi_bar, family_outcome, control_inference,
                     verbose) {
  B <- control_inference$num_boot
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 2)
    stop("`control_inference$num_boot` must be a number of at least 2.")
  B <- as.integer(B)
  cores <- control_inference$cores
  cores <- if (is.null(cores)) 1L else as.integer(cores)
  if (cores > 1L && .Platform$OS.type == "windows") { # nocov start
    warning("The bootstrap runs on one core on Windows.")
    cores <- 1L
  } # nocov end
  data <- get("data", envir = env)
  n <- nrow(data)
  case_weights <- get("case_weights", envir = env)
  unit <- is.null(case_weights) || all(case_weights == 1)
  if (!is.null(val)) val <- mismeasured::as_validation_sample(val)
  # known probabilities given per row travel with their rows
  rowwise <- Filter(function(nm) {
    v <- get(nm, envir = env)
    K == 2L && !is.null(v) && n > 1L && length(v) == n
  }, c("p01", "p10", "pi_z"))

  # a replicate needs only the coefficients: no variance, and a replicate
  # without a root is held at the bound instead of failing
  ctrl <- if (is.null(mc_control)) mismeasured::control_mc() else mc_control
  ctrl$variance <- "conditional"
  ctrl$on_ill <- "none"
  ctrl$on_no_root <- "bound"
  ctrl$covariate_check <- "none"
  call <- mc_call
  call$method <- mc_method
  call$mc_control <- quote(mc_control)

  totals <- is.null(svydesign)
  if (!totals) {
    newdata <- svydesign$variables
    d <- weights(svydesign)
    rep_des <- survey::as.svrepdesign(svydesign,
                                      type = control_inference$rep_type,
                                      replicates = B)
    var_prob <- as.numeric(stats::vcov(survey::svymean(~.y_mc_hat, rep_des)))
    W <- weights(rep_des, type = "analysis")
    paired <- ncol(W) == B &&
      isTRUE(all.equal(rep_des$scale * (B - 1), 1)) &&
      all(rep_des$rscales == 1)
  } else {
    var_prob <- 0
    linkinv <- switch(family_outcome, gaussian = gaussian(),
                      binomial = binomial(), poisson = poisson())$linkinv
  }

  # the resamples are drawn here, before any fit, so that the replicates
  # do not depend on the number of cores
  if (verbose) message("Bootstrap: drawing ", B, " replicates...")
  plans <- lapply(seq_len(B), function(b) {
    if (unit) {
      idx <- sample.int(n, n, replace = TRUE)
      w <- if (!is.null(case_weights)) case_weights[idx]
    } else {
      cnt <- drop(stats::rmultinom(1L, max(1, round(sum(case_weights))),
                                   case_weights))
      idx <- which(cnt > 0)
      w <- cnt[idx]
    }
    list(b = b, idx = idx, w = w,
         val = if (!is.null(val)) .resample_validation(val, idx))
  })

  one <- function(p) {
    e <- new.env(parent = env)
    e$data <- data[p$idx, , drop = FALSE]
    e$case_weights <- p$w
    for (nm in rowwise) e[[nm]] <- get(nm, envir = env)[p$idx]
    if (!is.null(p$val)) e$val <- list(mcglm = p$val)
    e$mc_control <- ctrl
    fit <- tryCatch(suppressWarnings(eval(call, e)),
                    error = function(err) NULL)
    if (is.null(fit)) return(c(NA_real_, NA_real_))
    if (totals) {
      est <- as.numeric(linkinv(sum(xi_bar * coef(fit, method = mc_method))))
      return(c(est, est))
    }
    pred <- tryCatch(predict(fit, newdata = newdata, type = "response",
                             method = mc_method),
                     error = function(err) NULL)
    if (is.null(pred) || anyNA(pred)) return(c(NA_real_, NA_real_))
    c(sum(d * pred) / sum(d),
      if (paired) sum(W[, p$b] * pred) / sum(W[, p$b]) else NA_real_)
  }
  if (verbose) message("Bootstrap: refitting mcglm in ", B,
                       " replicates on ", cores, " core(s)...")
  res <- if (cores > 1L) parallel::mclapply(plans, one, mc.cores = cores)
         else lapply(plans, one)
  res <- do.call(rbind, res)
  ok <- !is.na(res[, 1L])
  if (sum(ok) < 2L)
    stop("Bootstrap: fewer than two replicates could be fitted.")
  if (any(!ok))
    warning(sum(!ok), " of ", B, " bootstrap replicates could not be ",
            "fitted and were dropped.")
  list(var_nonprob = stats::var(res[ok, 1L]),
       var_prob = var_prob,
       sample = if (totals || paired) res[ok, 2L],
       B = B, failed = sum(!ok))
}
