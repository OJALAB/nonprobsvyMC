# ---------------------------------------------------------------------------
# nonprob_mc() -- mass-imputation estimator with a misclassification-corrected
# outcome model (mismeasured::mcglm), returning a nonprob-class object so the
# nonprobsvy S3 methods work unchanged.
# ---------------------------------------------------------------------------

#' Mass imputation with a misclassified covariate in the outcome model
#'
#' Estimates the population mean of an outcome observed only in a
#' non-probability sample by mass imputation onto a probability sample,
#' correcting the outcome model for a misclassified discrete covariate.
#' The interface mirrors \code{\link[nonprobsvy]{nonprob}} (mass-imputation
#' arguments only); the misclassified covariate is declared with the
#' \code{\link[mismeasured]{mc}} formula term, e.g.
#' \code{y ~ mc(z, Pi) + x1 + x2}.
#'
#' The outcome model is fit by \code{\link[mismeasured]{mcglm}} on the
#' non-probability sample, where only the misclassified proxy of \code{z}
#' is available. Predictions are made on the probability sample, which is
#' assumed to carry the \emph{true} \code{z} (see \sQuote{Details}), and
#' the population mean is the survey-weighted mean of these predictions.
#'
#' @details
#' \strong{Estimator.} With \eqn{\hat\psi} from the outcome model chosen by
#' \code{mc_method} and \eqn{w_i} the design weights,
#' \deqn{\hat{\bar Y} = \frac{\sum_{i \in S_P} w_i \,
#'   \mu(\hat\psi^\top \xi_i)}{\sum_{i \in S_P} w_i},}
#' computed via \code{\link[survey]{svymean}} (Hajek form, matching
#' \code{nonprob()}'s mass-imputation estimator).
#'
#' \strong{Variance.} \code{var_prob} is the design-based variance of the
#' weighted mean of predictions, from \pkg{survey} (any design supported
#' by \code{svydesign()}). \code{var_nonprob} accounts for the estimation
#' of \eqn{\hat\psi} via the method-specific linearization
#' \deqn{\widehat{V}_{NP} = G_P^\top V_\psi G_P,}
#' with \eqn{V_\psi} the method-specific coefficient covariance returned by
#' \code{mismeasured}'s \code{vcov.mcglm()} method and
#' \eqn{G_P = \hat N^{-1} \sum_{i \in S_P} w_i\, \dot\mu(\hat\psi^\top
#' \xi_i)\, \xi_i}. This covariance accounts for optional frequency weights
#' supplied through \code{case_weights}; it is already on the coefficient
#' covariance scale and receives no additional sample-size normalization.
#'
#' \strong{Known population totals or means instead of a probability
#' sample.} When \code{pop_totals} (or \code{pop_means} with
#' \code{pop_size}) is supplied instead of \code{svydesign}, the estimator
#' plugs the population means of the regressors into the inverse link,
#' \deqn{\hat{\bar Y} = \mu\!\left(\hat\psi^\top \bar\xi_N\right), \qquad
#'   \bar\xi_N = \mathrm{pop\_totals} / N,}
#' matching \code{nonprob()}'s mass-imputation estimator with
#' \code{pop_totals}. For \code{family_outcome = "gaussian"} (identity
#' link) this equals the population mean of the predictions exactly. For
#' \code{"binomial"} and \code{"poisson"} the link is nonlinear, so
#' \eqn{\mu(\hat\psi^\top \bar\xi_N) \neq N^{-1}\sum_i
#' \mu(\hat\psi^\top \xi_i)} in general and the plug-in adds an
#' approximation bias on top of the usual estimation error; a warning is
#' issued. Prefer unit-level \code{svydesign} data for nonlinear families
#' when available. The reported variance is the outcome-model component
#' only (\code{var_prob = 0}): the totals are treated as known constants.
#'
#' \strong{The probability sample must carry the true covariate.} The
#' column named inside \code{mc()} is taken at face value in
#' \code{svydesign$variables}: pass the true category there. If the
#' probability sample also only has a proxy, the returned estimator does
#' not correct for that (a marginalization extension is planned).
#'
#' \strong{Misclassification parameters.} The \eqn{K \times K}
#' column-stochastic misclassification matrix, with \code{Pi[j, l]} the
#' probability that the proxy is category \eqn{j - 1} when the true
#' category is \eqn{l - 1}, is given in the formula, \code{mc(z, Pi)}. For
#' a binary \code{z}, \code{p01} and \code{p10} may be given instead (not
#' together with a matrix). The prevalence of the true category is given
#' by \code{pi_z}. Without a \code{validation} sample the supplied values
#' are treated as known and the reported variance conditions on them.
#'
#' The corrected score uses the prevalence \eqn{\rho(x) = P(z = 1 \mid x)}
#' of the true category in the non-probability sample, not only the
#' misclassification probabilities: in the binary case its drift
#' correction has \eqn{c_1 = p_{01}(1 - \rho)} and
#' \eqn{c_2 = p_{01}(1 - \rho) - p_{10}\rho}. A single \code{pi_z} (and
#' single \code{p01}, \code{p10}) therefore assumes that these
#' probabilities do not depend on the covariates; when the true category
#' depends on them, the estimator is biased. For known
#' covariate-dependent probabilities in the binary case give \code{pi_z},
#' and if needed \code{p01} and \code{p10} (then without a matrix in
#' \code{mc()}), as one value per row of \code{data}; to estimate them
#' from a validation sample use \code{prevalence_formula} and
#' \code{misclass_formula} (see below).
#'
#' When the matrix is supplied without \code{pi_z}, \code{mcglm()}
#' estimates a single prevalence from the proxies of \code{data}
#' (\eqn{\Pi^{-1}} times the proxy shares, by EM). For
#' \code{mc_method = "cs"} the sampling variance of this estimate is
#' included in \eqn{V_\psi} and so in \code{var_nonprob}; \code{"bca"}
#' and \code{"bcm"} keep their drifting-regime variance. With \code{p01}
#' and \code{p10} instead of a matrix, \code{pi_z} is required.
#'
#' \strong{Misclassification probabilities estimated from a validation
#' sample.} When \code{validation} is supplied, the misclassification
#' matrix \eqn{\Pi} and the prevalence \eqn{\pi} are estimated by
#' empirical proportions from a validation sample that observes both the
#' true category and its proxy, and the corrected-score estimator
#' (\code{mc_method = "cs"}, required) is fitted with these plug-in
#' values \eqn{\hat\eta = (\hat\pi, \hat\Pi)}. The coefficient
#' covariance \eqn{V_\psi} returned by \code{vcov.mcglm()} then accounts
#' for the estimation of \eqn{\eta}. With \emph{external} validation
#' (\code{list(z = , z_hat = )}: an independent sample of size
#' \eqn{n_V} with the same misclassification probabilities as the
#' non-probability sample)
#' \deqn{\hat\Sigma_{\mathrm{ext}} = \hat J^{-1}\left\{\hat S +
#'   \frac{n}{n_V}\hat D \hat\Sigma_\eta \hat D^\top\right\}
#'   (\hat J^{-1})^\top,}
#' and with \emph{internal} validation (\code{list(z = , index = )}: a
#' simple random subsample of \eqn{n_V} rows of \code{data}, which stay
#' in the outcome fit through their proxies)
#' \deqn{\hat\Sigma_{\mathrm{int}} = \hat J^{-1}\left\{\hat S +
#'   \frac{n}{n_V}\hat D \hat\Sigma_\eta \hat D^\top
#'   + \hat\Gamma\hat D^\top + \hat D\hat\Gamma^\top\right\}
#'   (\hat J^{-1})^\top,}
#' where \eqn{\hat J} and \eqn{\hat S} are the bread and meat of the
#' corrected score \eqn{\phi_i(\psi, \eta)}, \eqn{\hat D = n^{-1}
#' \sum_i \partial\phi_i/\partial\eta^\top}, \eqn{\hat\Sigma_\eta}
#' is the empirical covariance of the validation-sample influence
#' functions of \eqn{\hat\eta}, and \eqn{\hat\Gamma} is the sample
#' covariance between \eqn{\phi_i} and those influence functions over
#' the validated rows (the overlap term). \eqn{V_\psi = n^{-1}
#' \hat\Sigma} enters \code{var_nonprob} through the same prediction
#' gradient as above. The matrix in \code{mc()} and \code{p01},
#' \code{p10} and \code{pi_z} may be omitted (they are estimated from the validation sample); if
#' supplied, they must equal the empirical estimates. Not available with
#' non-unit \code{case_weights}.
#'
#' \strong{Covariate-dependent probabilities from the validation
#' sample.} With \code{prevalence_formula} (e.g. \code{~ x1}) and/or
#' \code{misclass_formula}, \code{mcglm()} fits regression models for the
#' prevalence \eqn{\rho(x)} and the misclassification probabilities on
#' the validation sample and uses the per-row probabilities in the
#' corrected score. With \eqn{w(x)} the covariates of these models, they
#' are the working models \eqn{\rho(x; \eta_\rho)}, \eqn{p_{01}(x;
#' \eta_{01})} and \eqn{p_{10}(x; \eta_{10})}; the constant case above is
#' \eqn{w \equiv 1}. Their coefficients \eqn{\eta} enter the stacked
#' sandwich, so \eqn{V_\psi} (and \code{var_nonprob}) accounts for their
#' estimation.
#' The matrix in \code{mc()} and \code{p01}, \code{p10} and \code{pi_z}
#' must then be omitted. The model variables are taken from \code{data}; for an
#' external sample they are needed for the audited units too, so pass
#' \code{validation = mismeasured::validation_sample(z, z_hat, data = )}.
#' The validation sample must share the conditional prevalence and
#' misclassification probabilities given \eqn{w(x)} with \code{data}
#' (e.g. a subsample of \code{data} selected with probabilities that
#' depend on \eqn{x} only). \code{mcglm()} warns when an internal
#' validation sample shows that the true category depends on the
#' covariates of the outcome model while the prevalence is held
#' constant.
#'
#' \strong{Validation sample objects.} \code{validation} may also be a
#' \code{\link[mismeasured]{validation_sample}} object, which can carry
#' design weights or strata (e.g. an audit stratified by the proxy, or an
#' internal subsample drawn with covariate-dependent probabilities) and
#' the covariates of an external sample. It is passed to \code{mcglm()}
#' unchanged, which estimates the misclassification probabilities from it
#' (design-weighted); the matrix in \code{mc()} and \code{p01},
#' \code{p10} and \code{pi_z} must be omitted. For a simple random validation sample it gives the
#' same result as the list form.
#'
#' The corrected score uses the \emph{prevalence} \eqn{\pi} of the true
#' category in the non-probability sample, not only \eqn{\Pi}. Both are
#' estimated from the validation sample, so an \emph{external} validation
#' sample must come from the same population as \code{data} (e.g. a
#' validated part of the same big-data source), with the same
#' \eqn{(\pi, \Pi)}, as assumed by the theorem. Do not use the
#' probability sample or a general-population sample for this purpose:
#' when selection into the non-probability source is related to the
#' misclassified variable, their prevalence differs from that of
#' \code{data} and the correction is biased, even though \eqn{\Pi} itself
#' would transport under non-differential misclassification. An
#' \emph{internal} subsample of \code{data} has no such issue.
#'
#' \strong{Bootstrap variance.} With \code{control_inference =
#' control_inf(var_method = "bootstrap", num_boot = B)} the variance is
#' estimated by resampling instead. Each of the \eqn{B} replicates draws
#' the rows of \code{data} with replacement (a row with frequency weight
#' \eqn{w} counts as \eqn{w} units) and the validation sample with them:
#' the units of an internal sample travel with their rows, an external
#' sample is resampled within its strata. Known misclassification
#' probabilities stay fixed (row-wise \code{p01}, \code{p10} and
#' \code{pi_z} travel with their rows), and \code{mcglm()} is refitted, so
#' whatever it estimated is estimated again: the probabilities from the
#' validation sample, the prevalence from the proxies (EM), the prevalence
#' and misclassification models. \code{var_nonprob} is the variance of the
#' \eqn{B} estimates with the probability sample's weights held fixed, and
#' \code{var_prob} the replicate variance of the probability-sample mean
#' of the predictions, from \code{survey::as.svrepdesign(svydesign, type =
#' rep_type)} (zero with \code{pop_totals}); the two samples are
#' independent, so the variance is their sum. With \code{rep_type =
#' "subbootstrap"} (the default) the \eqn{b}-th replicate is also paired
#' with the \eqn{b}-th design replicate, which gives \eqn{B} replicates of
#' the whole estimator in \code{boot_sample} (\code{keep_boot = TRUE}), and
#' \code{confint()} then reports percentile intervals. \code{cores > 1}
#' refits the replicates in parallel (not on Windows); they are drawn
#' before any fit, so the result does not depend on the number of cores.
#' A replicate that cannot be fitted is dropped with a warning.
#'
#' @param data A \code{data.frame} with the non-probability sample
#'   (outcome, proxy covariate, auxiliary variables).
#' @param outcome Formula for the outcome model with exactly one
#'   \code{\link[mismeasured]{mc}} term, e.g. \code{y ~ mc(z, Pi) + x1},
#'   which carries the known misclassification matrix \code{Pi}. Write
#'   \code{mc(z)} when \code{p01}/\code{p10} or \code{validation} supply
#'   the misclassification probabilities instead.
#' @param svydesign A \code{\link[survey]{svydesign}} object describing the
#'   probability sample; its variables must include the covariates of
#'   \code{outcome} with the \code{mc()} variable holding the \emph{true}
#'   category. Alternatively supply \code{pop_totals} or \code{pop_means}
#'   (see below); exactly one of the three must be given.
#' @param pop_totals Optional named numeric vector of \emph{population}
#'   totals of the outcome-model regressors, as in
#'   \code{\link[nonprobsvy]{nonprob}}: the first element must be named
#'   \code{"(Intercept)"} and hold the population size \eqn{N}, followed
#'   by the totals of the \code{mc()} variable (its \emph{true} version)
#'   and of the remaining covariates. For a binary integer-coded
#'   \code{mc()} variable the total is named after the variable (e.g.
#'   \code{z}); for \eqn{K > 2} integer coding use \code{z1, ..., z(K-1)}
#'   (totals of the indicators \eqn{1(z = k)}); for a factor use the
#'   \code{model.matrix} dummy names (e.g. \code{zyes}).
#' @param pop_means Optional named numeric vector of population \emph{means}
#'   of the regressors (no intercept element); requires \code{pop_size} and
#'   is converted internally to \code{pop_totals}.
#' @param pop_size Optional fixed population size; with \code{svydesign} it
#'   defaults to the sum of the design weights, with \code{pop_totals} it
#'   is taken from the \code{"(Intercept)"} element, and with
#'   \code{pop_means} it is required.
#' @param method_outcome Outcome-model method; only \code{"mcglm"} is
#'   available.
#' @param family_outcome Outcome family: \code{"gaussian"},
#'   \code{"binomial"} or \code{"poisson"} (canonical links, as required
#'   by the correction theory).
#' @param mc_method Which misclassification correction the estimator uses:
#'   \code{"cs"} (corrected score, default), \code{"bca"}, \code{"bcm"}
#'   or \code{"naive"}. All requested corrections are kept in the fitted
#'   outcome model for diagnostics.
#' @param p01,p10 For a binary \code{z}, the known false-positive and
#'   false-negative probabilities \eqn{P(\hat z = 1 \mid z = 0)} and
#'   \eqn{P(\hat z = 0 \mid z = 1)}, instead of a matrix in \code{mc()};
#'   one value, or one per row of \code{data} (covariate-dependent). They
#'   require \code{pi_z}. Passed to \code{\link[mismeasured]{mcglm}}.
#' @param pi_z Known prevalence of the true category in the
#'   non-probability sample: \eqn{P(z = 1)} for a binary \code{z}, one
#'   value or one per row of \code{data} (covariate-dependent), or a
#'   vector of the \eqn{K} class probabilities. Omitted with a matrix in
#'   \code{mc()}, it is estimated from the proxies (see
#'   \sQuote{Details}). Passed to \code{\link[mismeasured]{mcglm}}.
#' @param case_weights Optional frequency weights for the non-probability
#'   sample. They are passed to \code{mcglm()}, including its method-specific
#'   coefficient covariance calculation.
#' @param validation Optional validation sample used to estimate the
#'   misclassification probabilities (see \sQuote{Details}). Either
#'   \code{list(z = true, z_hat = proxy)} for an external validation
#'   sample independent of \code{data} but drawn from the same population
#'   (same prevalence and misclassification probabilities; see
#'   \sQuote{Details}), or \code{list(z = true, index =
#'   rows)} for an internal validation subsample, where \code{index} gives
#'   the row numbers of \code{data} whose true category is \code{z}
#'   (their proxies are taken from \code{data}). Categories are coded as
#'   the \code{mc()} variable in \code{data}: integers \code{0, ...,
#'   K-1} or the same factor levels. Alternatively a
#'   \code{\link[mismeasured]{validation_sample}} object, e.g. for a
#'   weighted or stratified audit, or for an external sample with the
#'   covariates of \code{prevalence_formula}/\code{misclass_formula}
#'   (\code{data = }). Requires \code{mc_method = "cs"}.
#' @param prevalence_formula,misclass_formula Optional one-sided formulas
#'   (e.g. \code{~ x1}) for a prevalence and misclassification
#'   probabilities that depend on covariates, estimated from
#'   \code{validation} by \code{\link[mismeasured]{mcglm}}. Require
#'   \code{validation}; see \sQuote{Details}.
#' @param mc_control Optional \code{\link[mismeasured]{control_mc}}
#'   object passed to \code{mcglm()}: how the misclassification
#'   probabilities are estimated and how their uncertainty enters the
#'   coefficient covariance that \code{var_nonprob} uses. \code{NULL}
#'   (default) uses \code{mcglm()}'s defaults.
#' @param control_outcome,control_inference Control lists, as in
#'   \code{\link[nonprobsvy]{nonprob}} (stored on the object; used by the
#'   \code{nonprobsvy} methods). \code{control_inference$alpha} sets the
#'   level of the reported confidence interval (default 0.05);
#'   \code{var_method = "bootstrap"} estimates the variance by resampling,
#'   with \code{num_boot}, \code{rep_type}, \code{cores} and
#'   \code{keep_boot} (see \sQuote{Details}). Its other elements are not
#'   used.
#' @param verbose Logical, print progress information.
#' @param se Logical, compute the variance (default \code{TRUE}).
#'
#' @return An object of classes \code{nonprob} and \code{nonprob_mc} with
#'   the same structure as a mass-imputation fit from
#'   \code{\link[nonprobsvy]{nonprob}}, so \code{print()},
#'   \code{summary()}, \code{confint()}, \code{nobs()}, \code{weights()}
#'   and \code{pop_size()} from \pkg{nonprobsvy} work unchanged. The
#'   \code{outcome} element stores the full \code{mcglm} fit
#'   (\code{fit$outcome[[1]]$model_fitted}) and, when a validation sample
#'   was used, a \code{validation} list with its type, size, the
#'   estimated \code{Pi} and \code{pi_z} (\code{NULL} when they depend on
#'   covariates; the per-row values are in
#'   \code{model_fitted$misclass}) and the formulas; \code{svydesign} is the
#'   updated design carrying the predictions in \code{.y_mc_hat} (useful
#'   for domain estimation with \code{\link[survey]{svyby}}; note the
#'   design-only variance there omits \code{var_nonprob}). With the
#'   bootstrap, \code{boot_sample} holds the replicate estimates of the
#'   whole estimator (a one-column matrix; \code{NULL} unless
#'   \code{rep_type = "subbootstrap"} or population totals are used).
#'
#' @references
#' Kim, J. K., Park, S., Chen, Y. and Wu, C. (2021). Combining
#' non-probability and probability survey samples through mass imputation.
#' \emph{Journal of the Royal Statistical Society: Series A}, 184(3),
#' 941--963. \doi{10.1111/rssa.12696}
#'
#' @examples
#' \donttest{
#' library(survey)
#' set.seed(1)
#' N  <- 50000
#' x1 <- rnorm(N)
#' z  <- rbinom(N, 1, 0.4)
#' y  <- rpois(N, exp(0.8 * z - 0.5 + 0.7 * x1))
#' Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
#' z_hat <- ifelse(z == 1, 1 - rbinom(N, 1, 0.15), rbinom(N, 1, 0.10))
#'
#' # non-probability sample (proxy z), probability sample (true z, no y)
#' s_np  <- rbinom(N, 1, plogis(-2.5 + 0.5 * x1)) == 1
#' df_np <- data.frame(y = y, z = z_hat, x1 = x1)[s_np, ]
#' s_p   <- sample.int(N, 1000)
#' des   <- svydesign(ids = ~1, weights = rep(N / 1000, 1000),
#'                    data = data.frame(z = z[s_p], x1 = x1[s_p]))
#'
#' fit <- nonprob_mc(data = df_np, outcome = y ~ mc(z, Pi) + x1,
#'                   svydesign = des, family_outcome = "poisson")
#' fit
#' summary(fit)
#' cbind(naive = mean(y), corrected = fit$output$mean, true = mean(y))
#'
#' # misclassification probabilities estimated from an internal
#' # validation subsample (true z known for 300 rows of df_np); the
#' # variance then includes the validation uncertainty
#' idx <- sample.int(nrow(df_np), 300)
#' fit_v <- nonprob_mc(data = df_np, outcome = y ~ mc(z) + x1,
#'                     svydesign = des, family_outcome = "poisson",
#'                     validation = list(z = z[s_np][idx], index = idx))
#' fit_v$outcome[[1]]$validation$Pi
#' c(known_Pi = fit$output$SE, estimated_Pi = fit_v$output$SE)
#' }
#'
#' @seealso \code{\link[nonprobsvy]{nonprob}},
#'   \code{\link[mismeasured]{mcglm}}, \code{\link[mismeasured]{mc}}
#' @export
nonprob_mc <- function(data,
                       outcome = NULL,
                       svydesign = NULL,
                       pop_totals = NULL,
                       pop_means = NULL,
                       pop_size = NULL,
                       method_outcome = c("mcglm"),
                       family_outcome = c("gaussian", "binomial", "poisson"),
                       mc_method = c("cs", "bca", "bcm", "naive"),
                       p01 = NULL,
                       p10 = NULL,
                       pi_z = NULL,
                       case_weights = NULL,
                       validation = NULL,
                       prevalence_formula = NULL,
                       misclass_formula = NULL,
                       mc_control = NULL,
                       control_outcome = control_out(),
                       control_inference = control_inf(),
                       verbose = FALSE,
                       se = TRUE) {

  cl <- match.call()
  method_outcome <- match.arg(method_outcome)
  family_outcome <- match.arg(family_outcome)
  mc_method      <- match.arg(mc_method)

  # ---- input checks --------------------------------------------------
  if (!inherits(outcome, "formula"))
    stop("'outcome' must be a formula with an mc() term, ",
         "e.g. y ~ mc(z, Pi) + x1.")
  if (!is.data.frame(data))
    stop("'data' must be a data.frame with the non-probability sample.")

  # population-quantity validation, as in nonprobsvy::nonprob()
  if (!is.null(pop_totals) && !is.vector(pop_totals))
    stop("The `pop_totals` argument must be a vector.")
  if (!is.null(pop_means) && !is.vector(pop_means))
    stop("The `pop_means` argument must be a vector.")
  if (!is.null(pop_size) &&
      (!is.numeric(pop_size) || length(pop_size) != 1 || is.na(pop_size) ||
       !is.finite(pop_size) || pop_size <= 0))
    stop("The `pop_size` argument must be a positive numeric scalar.")
  if (!is.null(pop_totals) && !is.null(pop_means))
    stop("Specify one of the `pop_totals` or `pop_means` arguments, ",
         "not both.")
  if (!is.null(pop_means) && is.null(pop_size))
    stop("The `pop_size` argument must be supplied when `pop_means` ",
         "is supplied.")
  if (!is.null(svydesign) && (!is.null(pop_totals) || !is.null(pop_means)))
    stop("Specify either `svydesign` or `pop_totals`/`pop_means`, ",
         "not both.")
  if (is.null(svydesign) && is.null(pop_totals) && is.null(pop_means))
    stop("Either `svydesign` or `pop_totals`/`pop_means` must be ",
         "provided.")
  if (!is.null(pop_totals) &&
      (is.null(names(pop_totals)) || names(pop_totals)[1] != "(Intercept)"))
    stop("`pop_totals` must be a named numeric vector whose first element ",
         "is named `(Intercept)` (the population size N), followed by the ",
         "covariate population totals.")
  if (!is.null(pop_means) && is.null(names(pop_means)))
    stop("`pop_means` must be a named numeric vector.")
  if (!is.null(svydesign) && !inherits(svydesign, "survey.design"))
    stop("'svydesign' must be a survey::svydesign object ",
         "(the probability sample).")
  alpha <- control_inference$alpha
  if (is.null(alpha) || !is.numeric(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("`control_inference$alpha` must be a number in (0, 1).")

  if (is.null(pop_totals) && !is.null(pop_means)) {
    pop_totals <- c(pop_size, pop_size * pop_means)
    names(pop_totals) <- c("(Intercept)", names(pop_means))
  } else if (!is.null(pop_totals)) {
    pop_size <- unname(pop_totals["(Intercept)"])
    if (!is.finite(pop_size) || pop_size <= 0)
      stop("The `(Intercept)` element of `pop_totals` (the population ",
           "size N) must be a positive number.")
  }
  if (!is.null(pop_size) && pop_size < nrow(data))
    stop("The `pop_size` argument cannot be smaller than sample size.")

  # parse the mc() outcome formula on both samples; the probability
  # sample carries no outcome, mc_parse_formula() allows that. The mc()
  # matrix is evaluated in the formula's own environment.
  parts_nons <- mc_parse_formula(outcome, data, env = environment(outcome))
  mc_var     <- .mc_variable_name(outcome)
  # the misclassification matrix comes from mc(z, Pi) only; an mc() matrix
  # that cannot be found is returned as NULL by mc_parse_formula()
  Pi <- parts_nons$Pi
  mc_term <- .mc_call(outcome)
  if (length(mc_term) > 2L && is.null(Pi))
    stop("The misclassification matrix `", deparse1(mc_term[[3]]),
         "` in mc() was not found in the environment of `outcome`.")
  if (!is.null(Pi) && (!is.null(p01) || !is.null(p10)))
    stop("Give the misclassification probabilities either as the matrix ",
         "in mc(z, Pi) or as `p01`/`p10` (binary z), not both.")

  # ---- validation sample: estimated misclassification probabilities ---
  # With a validation list and no covariate models, the probabilities used
  # by the corrected score are the empirical proportions from the
  # validation sample, which mcglm() estimates from it; any user-supplied
  # values must agree with them (they are checked here). With a
  # validation_sample() object (possibly weighted or stratified) or with
  # prevalence/misclassification models, mcglm() estimates them itself,
  # per row in the latter case, so none may be supplied.
  mc_models <- !is.null(prevalence_formula) || !is.null(misclass_formula)
  for (f in list(prevalence_formula, misclass_formula))
    if (!is.null(f) && (!inherits(f, "formula") || length(f) != 2L))
      stop("`prevalence_formula` and `misclass_formula` must be one-sided ",
           "formulas, e.g. ~ x1.")
  if (mc_models && is.null(validation))
    stop("`prevalence_formula` and `misclass_formula` are estimated from a ",
         "validation sample; supply `validation`. For known ",
         "covariate-dependent probabilities give `pi_z` (and `p01`, ",
         "`p10`) per row of `data` instead.")
  if (!is.null(mc_control) && !inherits(mc_control, "mc_control"))
    stop("`mc_control` must be created by mismeasured::control_mc().")
  val <- NULL
  by_mcglm <- FALSE
  if (!is.null(validation)) {
    if (mc_method != "cs")
      stop("`validation` is available only with mc_method = \"cs\": the ",
           "variance with misclassification probabilities estimated from ",
           "a validation sample is derived for the corrected-score ",
           "estimator only.")
    if (!is.null(case_weights) && any(case_weights != 1))
      stop("`validation` cannot be combined with non-unit `case_weights`.")
    by_mcglm <- mc_models || inherits(validation, "mc_validation")
    if (by_mcglm) {
      if (!is.null(Pi) || !is.null(pi_z) || !is.null(p01) || !is.null(p10))
        stop("With a validation_sample() object or `prevalence_formula`/",
             "`misclass_formula`, mcglm() estimates the misclassification ",
             "probabilities from `validation`; omit the matrix in mc() and ",
             "p01, p10 and pi_z.")
      val <- if (inherits(validation, "mc_validation"))
        list(mcglm = validation, n = validation$n,
             type  = if (is.null(validation$index)) "external" else "internal")
      else .prepare_validation(validation, parts_nons$z_levels,
                               parts_nons$K, mc_var, parts_nons$z_hat)
    } else {
      val <- .prepare_validation(validation, parts_nons$z_levels,
                                 parts_nons$K, mc_var, parts_nons$z_hat)
      mismatch <- function(supplied, estimated)
        !is.null(supplied) &&
          (length(supplied) != length(estimated) ||
           any(!is.finite(supplied)) ||
           max(abs(as.numeric(supplied) - as.numeric(estimated))) > 1e-8)
      if (mismatch(Pi, val$Pi) || mismatch(pi_z, val$pi_z) ||
          (parts_nons$K == 2L &&
           (mismatch(p01, val$Pi[2, 1]) || mismatch(p10, val$Pi[1, 2]))))
        stop("With `validation`, the misclassification probabilities are ",
             "estimated from the validation sample; the matrix in mc() or ",
             "the supplied p01/p10/pi_z differ from these empirical ",
             "estimates. Omit them or pass the validation-sample estimates.")
      # mcglm() re-estimates the same proportions from `validation`; passing
      # only the sample lets its replicates (control_mc(variance =
      # "bootstrap")) and ours re-estimate them
      Pi <- pi_z <- p01 <- p10 <- NULL
    }
  }

  totals_only <- is.null(svydesign)
  if (!totals_only) {
    vars_rand  <- svydesign$variables
    if (!mc_var %in% names(vars_rand))
      stop("The mc() variable '", mc_var, "' was not found in ",
           "svydesign$variables. The probability sample must carry the ",
           "TRUE category of '", mc_var, "'.")
    # Both samples must code the mc() variable the same way; a factor in
    # one and integer codes in the other would silently mis-align the
    # categories with Pi.
    z_fac_nons <- is.factor(data[[mc_var]]) || is.character(data[[mc_var]])
    z_fac_rand <- is.factor(vars_rand[[mc_var]]) ||
      is.character(vars_rand[[mc_var]])
    if (z_fac_nons != z_fac_rand)
      stop("The mc() variable '", mc_var, "' is ",
           if (z_fac_nons) "a factor/character" else "integer-coded",
           " in 'data' but ",
           if (z_fac_rand) "a factor/character" else "integer-coded",
           " in svydesign$variables; code it identically in both samples.")
    # For factors, recode the probability sample AGAINST the training
    # levels (mismeasured >= 0.7.0 errors on unseen levels).
    parts_rand <- mc_parse_formula(outcome, vars_rand,
                                   env = environment(outcome),
                                   require_y = FALSE,
                                   z_levels = parts_nons$z_levels,
                                   x_levels = parts_nons$x_levels)
    if (any(parts_rand$z_hat < 0L) || any(parts_rand$z_hat >= parts_nons$K))
      stop("svydesign$variables$", mc_var, " has categories outside ",
           "0, ..., K-1 (K = ", parts_nons$K, ").")
    n_rand <- nrow(vars_rand)
  } else {
    # totals-only path: align pop_totals with the xi = (z dummies, x)
    # regressor layout of mcglm. Dummy names follow model.matrix
    # conventions for factors and z1, ..., z(K-1) for K > 2 integers.
    parts_rand <- NULL
    n_rand <- 0L
    gamma_names <-
      if (!is.null(parts_nons$z_levels))
        paste0(mc_var, parts_nons$z_levels[-1])
      else if (parts_nons$K == 2L) mc_var
      else paste0(mc_var, seq_len(parts_nons$K - 1L))
    xi_names <- c(gamma_names, colnames(parts_nons$x))
    missing_totals <- setdiff(xi_names, names(pop_totals))
    if (length(missing_totals))
      stop("Outcome model and population totals have different names; ",
           "`pop_totals` is missing: ",
           paste(missing_totals, collapse = ", "), ".")
    pop_totals <- pop_totals[c("(Intercept)",
                               setdiff(xi_names, "(Intercept)"))]
    xi_bar <- unname(pop_totals[xi_names]) / pop_size
    if (family_outcome != "gaussian")
      warning("With `pop_totals`/`pop_means` and a nonlinear link (",
              family_outcome, "), the population mean of the predictions ",
              "is approximated by plugging the population means of the ",
              "regressors into the inverse link; this can add bias on top ",
              "of the usual estimation error. Prefer a unit-level ",
              "`svydesign` probability sample when available.")
  }

  y_name <- all.vars(outcome[[2]])
  y_nons <- parts_nons$y
  n_nons <- length(y_nons)

  # ---- outcome model on the non-probability sample --------------------
  # fit the requested correction last so that it is mcglm's default
  # method for coef()/predict()/vcov()
  methods_fit <- unique(c("naive", setdiff(c("bca", "bcm", "cs"), mc_method),
                          mc_method))
  if (verbose)
    message("Fitting mcglm (", family_outcome, ") with methods: ",
            paste(methods_fit, collapse = ", "))
  # optional arguments enter the call only when supplied, which keeps the
  # stored mcglm call free of NULL `validation` etc. expressions
  mc_call <- quote(mcglm(outcome, data = data,
                         family = family_outcome,
                         method = methods_fit,
                         p01 = p01, p10 = p10, pi_z = pi_z, Pi = Pi,
                         weights = case_weights))
  if (!is.null(val))
    mc_call$validation <- quote(val$mcglm)
  if (!is.null(prevalence_formula))
    mc_call$prevalence_formula <- quote(prevalence_formula)
  if (!is.null(misclass_formula))
    mc_call$misclass_formula <- quote(misclass_formula)
  if (!is.null(mc_control))
    mc_call$mc_control <- quote(mc_control)
  model_fitted <- eval(mc_call)

  # ---- predictions and point estimate ---------------------------------
  y_nons_pred <- predict(model_fitted, type = "response",
                         method = mc_method)
  residuals_y <- as.numeric(y_nons - y_nons_pred)

  if (!totals_only) {
    y_rand_pred <- predict(model_fitted, newdata = vars_rand,
                           type = "response", method = mc_method)
    svydesign_updated <- update(svydesign, .y_mc_hat = y_rand_pred)
    svydesign_mean    <- svymean(~.y_mc_hat, svydesign_updated)
    mu_hat <- as.numeric(svydesign_mean)
  } else {
    y_rand_pred <- NA
    svydesign_updated <- NULL
    fam <- switch(family_outcome,
                  gaussian = gaussian(),
                  binomial = binomial(),
                  poisson  = poisson())
    psi <- coef(model_fitted, method = mc_method)
    if (length(psi) != length(xi_bar))
      stop("Internal error: coefficient/pop_totals length mismatch.") # nocov
    mu_hat <- as.numeric(fam$linkinv(sum(xi_bar * psi)))
  }

  # ---- variance --------------------------------------------------------
  boot_sample <- NULL
  if (se && identical(control_inference$var_method, "bootstrap")) {
    boot <- .boot_mc(mc_call, environment(), mc_method, mc_control,
                     if (!is.null(val)) val$mcglm, parts_nons$K,
                     svydesign_updated, if (totals_only) xi_bar,
                     family_outcome, control_inference, verbose)
    var_prob    <- boot$var_prob
    var_nonprob <- boot$var_nonprob
    var_total   <- var_prob + var_nonprob
    se_total    <- sqrt(var_total)
    # replicate estimates of the whole estimator, for percentile intervals
    # (confint() of nonprobsvy)
    if (isTRUE(control_inference$keep_boot) && !is.null(boot$sample))
      boot_sample <- matrix(boot$sample, ncol = 1L,
                            dimnames = list(NULL, y_name))
  } else if (se) {
    if (!totals_only) {
      var_prob    <- as.numeric(attr(svydesign_mean, "var"))
      var_nonprob <- .var_nonprob_mc(model_fitted, mc_method, parts_rand,
                                     svydesign, family_outcome)
    } else {
      # totals are treated as known: no design-based component
      var_prob    <- 0
      var_nonprob <- .var_nonprob_mc_totals(model_fitted, mc_method,
                                            xi_bar, family_outcome)
    }
    var_total   <- var_prob + var_nonprob
    se_total    <- sqrt(var_total)
  } else {
    var_prob <- var_nonprob <- var_total <- se_total <- NA_real_
  }

  # confidence level from control_inference (alpha = 0.05 by default),
  # as in nonprob(); confint() recomputes the interval from the SE
  ci <- mu_hat + c(-1, 1) * qnorm(1 - alpha / 2) * se_total

  # ---- assemble the nonprob-class object -------------------------------
  X_nons <- .build_xi(parts_nons$z_hat, parts_nons$x, parts_nons$K)
  X_rand <- if (totals_only) NULL
            else .build_xi(parts_rand$z_hat, parts_rand$x, parts_nons$K)
  pop_size_fixed <- !is.null(pop_size)
  if (is.null(pop_size)) pop_size <- sum(weights(svydesign))

  validation_info <- NULL
  if (!is.null(val)) {
    est_Pi <- val$Pi
    est_pi <- val$pi_z
    if (by_mcglm) {
      # estimated by mcglm(); NULL when they vary by row (covariate models)
      est_Pi <- model_fitted$misclass$Pi
      est_pi <- if (!is.null(est_Pi)) model_fitted$misclass$pi_z
      if (!is.null(est_Pi) && !is.null(parts_nons$z_levels))
        dimnames(est_Pi) <- list(parts_nons$z_levels, parts_nons$z_levels)
    }
    validation_info <- list(type = val$type, n = val$n, Pi = est_Pi,
                            pi_z = est_pi, index = val$mcglm$index,
                            prevalence_formula = prevalence_formula,
                            misclass_formula = misclass_formula)
  }

  outcome_list <- list(
    model_fitted = model_fitted,
    coefficients = coef(model_fitted, method = mc_method),
    family       = family_outcome,
    mc_method    = mc_method,
    method       = "mcglm",
    validation   = validation_info
  )

  structure(
    list(
      call                = cl,
      data                = data,
      X                   = rbind(X_nons, X_rand),
      y                   = stats::setNames(list(y_nons), y_name),
      R                   = c(rep(1, n_nons), rep(0, n_rand)),
      ps_scores           = NULL,
      case_weights        = if (is.null(case_weights)) rep(1, n_nons)
                            else as.numeric(case_weights),
      ipw_weights         = NULL,
      control             = list(control_selection = NULL,
                                 control_outcome   = control_outcome,
                                 control_inference = control_inference),
      output              = data.frame(mean = mu_hat, SE = se_total,
                                       row.names = y_name),
      SE                  = data.frame(prob    = sqrt(var_prob),
                                       nonprob = sqrt(var_nonprob)),
      confidence_interval = data.frame(lower_bound = ci[1],
                                       upper_bound = ci[2],
                                       row.names = y_name),
      nonprob_size        = n_nons,
      prob_size           = n_rand,
      pop_size            = unname(pop_size),
      pop_size_fixed      = pop_size_fixed,
      pop_totals          = pop_totals,
      pop_means           = pop_means,
      outcome             = stats::setNames(list(outcome_list), y_name),
      selection           = NULL,
      boot_sample         = boot_sample,
      svydesign           = svydesign_updated,
      ys_rand_pred        = list(y_rand_pred),
      ys_nons_pred        = list(y_nons_pred),
      ys_resid            = list(residuals_y),
      estimator           = "mi",
      outcome_formula     = list(outcome),
      estimator_method    = paste0("mcglm (", family_outcome, ", ",
                                   mc_method,
                                   if (!is.null(val))
                                     paste0("; ", val$type,
                                            " validation, n_V = ", val$n),
                                   if (!is.null(prevalence_formula))
                                     paste0(", prevalence ",
                                            deparse1(prevalence_formula)),
                                   if (!is.null(misclass_formula))
                                     paste0(", misclassification ",
                                            deparse1(misclass_formula)),
                                   ")")
    ),
    class = c("nonprob_mc", "nonprob")
  )
}
