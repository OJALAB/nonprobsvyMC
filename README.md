
<!-- README.md is generated from README.Rmd. Please edit that file
     and rebuild with rmarkdown::render("README.Rmd"). -->

# nonprobsvyMC

<!-- badges: start -->

[![R-CMD-check](https://github.com/OJALAB/nonprobsvyMC/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/OJALAB/nonprobsvyMC/actions/workflows/R-CMD-check.yaml)
[![test-coverage](https://github.com/OJALAB/nonprobsvyMC/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/OJALAB/nonprobsvyMC/actions/workflows/test-coverage.yaml)
[![Codecov test
coverage](https://codecov.io/gh/OJALAB/nonprobsvyMC/graph/badge.svg)](https://app.codecov.io/gh/OJALAB/nonprobsvyMC)
<!-- badges: end -->

Misclassification-corrected mass imputation for non-probability samples:
bridges [nonprobsvy](https://github.com/ncn-foreigners/nonprobsvy) with
[mismeasured](https://github.com/OJALAB/mismeasured).

When the outcome model of a mass-imputation estimator contains a
discrete covariate observed with misclassification (e.g. an AI/ML-coded
label in a big non-probability source), the naive estimator is biased —
most visibly for **domain estimation**, where the attenuated coefficient
of the misclassified covariate propagates directly into the domain
means. `nonprob_mc()` corrects the outcome model with the BCA / BCM /
corrected-score estimators of `mismeasured::mcglm()` and returns a
regular `nonprob` object.

## Installation

``` r
# install.packages("pak")
pak::pak("nonprobsvy")             # CRAN, >= 0.3.0
pak::pak("OJALAB/mismeasured")     # >= 0.8.1
pak::pak("OJALAB/nonprobsvyMC")
```

## Usage at a glance

The declarations below are not run. `df_np` (outcome `y`, proxy `z`,
covariate `x1`), `design` (probability sample with the **true** `z`) and
`Pi` are created in the [example](#example). The other objects are
placeholders:

- `idx`, `z_true`: row numbers of the validated rows of `df_np` and
  their true categories;
- `audit`: an external validation sample with columns `z`, `z_hat` and
  `x1`;
- `rho_x`, `p01_x`, `p10_x`: known probabilities, one value per row of
  `df_np`;
- `N`, `N_z1`, `T_x1`: the population size and the population totals of
  the true `z` and of `x1`.

### Known misclassification probabilities

<table class="table">

<tr>

<th>

Scenario
</th>

<th>

Example code
</th>

</tr>

<tr>

<td>

Known misclassification matrix (`Pi`) and prevalence (`pi_z`)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z, Pi) + x1,
  svydesign = design,
  family_outcome = "poisson",
  pi_z = 0.4
)
```

</td>

</tr>

<tr>

<td>

Known misclassification matrix (`Pi`); prevalence estimated from the
proxies (no `pi_z`; its uncertainty enters the `"cs"` variance)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z, Pi) + x1,
  svydesign = design,
  family_outcome = "poisson"
)
```

</td>

</tr>

<tr>

<td>

Binary `z`: known error rates (`p01`, `p10`) instead of a matrix, and
prevalence (`pi_z`)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  p01 = 0.30, p10 = 0.05, pi_z = 0.4
)
```

</td>

</tr>

<tr>

<td>

Binary `z`: known covariate-dependent probabilities, one value per row
of `df_np` (`p01`, `p10`, `pi_z`)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  p01 = p01_x, p10 = p10_x, pi_z = rho_x
)
```

</td>

</tr>

<tr>

<td>

Bias-corrected estimator (`mc_method = "bca"` or `"bcm"`) instead of the
corrected score
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z, Pi) + x1,
  svydesign = design,
  family_outcome = "poisson",
  pi_z = 0.4,
  mc_method = "bcm"
)
```

</td>

</tr>

</table>

### Misclassification probabilities estimated from a validation sample

<table class="table">

<tr>

<th>

Scenario
</th>

<th>

Example code
</th>

</tr>

<tr>

<td>

Internal validation: a simple random subsample of `df_np`
(`validation = list(z, index)`)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  validation = list(z = z_true, index = idx)
)
```

</td>

</tr>

<tr>

<td>

External validation sample from the same population as `df_np`
(`validation = list(z, z_hat)`)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  validation = list(z = audit$z, z_hat = audit$z_hat)
)
```

</td>

</tr>

<tr>

<td>

Prevalence that depends on covariates (`prevalence_formula`), internal
validation
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  validation = list(z = z_true, index = idx),
  prevalence_formula = ~ x1
)
```

</td>

</tr>

<tr>

<td>

Prevalence and misclassification that depend on covariates
(`prevalence_formula`, `misclass_formula`), external validation with the
covariates (`validation_sample(data = )`)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  validation = mismeasured::validation_sample(
    audit$z, audit$z_hat, data = audit
  ),
  prevalence_formula = ~ x1,
  misclass_formula = ~ x1
)
```

</td>

</tr>

<tr>

<td>

Internal audit stratified by the proxy
(`validation_sample(strata = "z_hat")`, design-weighted estimates)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  validation = mismeasured::validation_sample(
    z_true, index = idx, strata = "z_hat"
  )
)
```

</td>

</tr>

<tr>

<td>

Estimated probabilities treated as known (`mc_control`: conditional
variance, for comparison)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  validation = list(z = z_true, index = idx),
  mc_control = mismeasured::control_mc(variance = "conditional")
)
```

</td>

</tr>

<tr>

<td>

Bootstrap variance (`control_inference`): each replicate resamples
`df_np` with the validation sample and refits `mcglm()`; the probability
sample enters through replicate weights. Also with known probabilities
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z) + x1,
  svydesign = design,
  family_outcome = "poisson",
  validation = list(z = z_true, index = idx),
  control_inference = nonprobsvy::control_inf(var_method = "bootstrap",
                                              num_boot = 500, cores = 4)
)
```

</td>

</tr>

</table>

### Population totals or means instead of a probability sample

<table class="table">

<tr>

<th>

Scenario
</th>

<th>

Example code
</th>

</tr>

<tr>

<td>

Population totals of the regressors, including the true `z`
(`pop_totals`)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z, Pi) + x1,
  pop_totals = c("(Intercept)" = N, z = N_z1, x1 = T_x1),
  family_outcome = "gaussian",
  pi_z = 0.4
)
```

</td>

</tr>

<tr>

<td>

Population means and size (`pop_means`, `pop_size`)
</td>

<td>

``` r
nonprob_mc(
  data = df_np,
  outcome = y ~ mc(z, Pi) + x1,
  pop_means = c(z = N_z1 / N, x1 = T_x1 / N),
  pop_size = N,
  family_outcome = "gaussian",
  pi_z = 0.4
)
```

</td>

</tr>

</table>

With totals or means, the estimate is the inverse link at the population
means of the regressors, `linkinv(psi' * pop_totals / N)`, as in
`nonprobsvy::nonprob()`, and `var_prob = 0`. This is the population mean
of the predictions only for `family_outcome = "gaussian"`. For
`"poisson"` and `"binomial"` it is a plug-in approximation whose bias
does not shrink with the sample sizes and is not in the standard error
(`nonprob_mc()` warns); prefer a probability sample (`svydesign`) for
these families. The totals of `z` are those of the **true** category.

## Example

A small simulation with a Poisson outcome and a binary covariate `z`
observed with known misclassification in the non-probability sample. The
probability sample carries the **true** `z` (and no outcome); the
non-probability sample carries only the proxy `z_hat`. The
misclassification is asymmetric (`P(z_hat = 1 | z = 0) = 0.30`,
`P(z_hat = 0 | z = 1) = 0.05`), so the proxy inflates the prevalence of
the `z = 1` category and the naive estimator is biased even for the
overall mean, not only for domains.

``` r
library(nonprobsvyMC)
library(nonprobsvy)
library(survey)

set.seed(1)
N   <- 50000   # population size
n_p <- 1000    # probability sample size (SRSWOR)

x1 <- rnorm(N)
z  <- rbinom(N, 1, 0.4)                        # true binary covariate
y  <- rpois(N, exp(1.0 * z - 0.5 + 0.7 * x1))  # outcome

# misclassified proxy: Pi[j, l] = P(z_hat = j - 1 | z = l - 1)
p01 <- 0.30; p10 <- 0.05
Pi  <- matrix(c(1 - p01, p01, p10, 1 - p10), 2, 2)
z_hat <- ifelse(z == 1, 1 - rbinom(N, 1, p10), rbinom(N, 1, p01))

# non-probability sample: informative selection on x1, proxy z only
s_np  <- rbinom(N, 1, plogis(-2.9 + 0.5 * x1)) == 1
df_np <- data.frame(y = y, z = z_hat, x1 = x1)[s_np, ]

# probability sample: true z observed, y NOT observed
s_p    <- sample.int(N, n_p)
design <- svydesign(ids = ~1, data = data.frame(z = z[s_p], x1 = x1[s_p]),
                    weights = rep(N / n_p, n_p), fpc = rep(N, n_p))
```

Declare the misclassified covariate with the `mc()` formula term and
pick the correction (`naive`, `bca`, `bcm` or the corrected-score `cs`):

``` r
fit <- nonprob_mc(
  data           = df_np,
  outcome        = y ~ mc(z, Pi) + x1,
  svydesign      = design,
  family_outcome = "poisson",
  mc_method      = "cs"
)
fit
#> A nonprob_mc object
#>  - estimator type: mass imputation
#>  - method: mcglm (poisson, cs)
#>  - auxiliary variables source: survey
#>  - vars selection: false
#>  - variance estimator: analytic
#>  - population size fixed: false
#>  - naive (uncorrected) estimator: 1.7309
#>  - selected estimator: 1.2764 (se=0.0464, ci=(1.1855, 1.3673))
```

The result is a regular `nonprob` object, so the usual methods work:

``` r
confint(fit)
#>   target lower_bound upper_bound
#> 1      y    1.185497     1.36727
fit$outcome[[1]]$model_fitted   # the underlying mcglm fit
#>
#> Call:
#> mcglm(formula = outcome, data = data, family = family_outcome,
#>     method = methods_fit, p01 = p01, p10 = p10, pi_z = pi_z,
#>     Pi = Pi, weights = case_weights)
#>
#> Family: poisson  |  n = 2913, K = 2, p = 3
#> Methods: naive, bca, bcm, cs
#>
#> Coefficients:
#>              NAIVE    BCA      BCM      CS
#> gamma         0.7053   0.9144   1.0353   1.0101
#> (Intercept)  -0.4489  -0.4914  -0.5151  -0.5189
#> x1            0.6778   0.6738   0.6708   0.6716
#>
#> Degrees of Freedom: 2913 Total (i.e. Null);  2910 Residual
#> Null Deviance:     8090
#> Residual Deviance: 3844  | AIC (naive): 8980
```

Compared with the naive mass-imputation estimator that ignores the
misclassification, and with the oracle that sees the true `z`:

``` r
fit_naive  <- nonprob(outcome = y ~ z + x1, data = df_np,
                      svydesign = design, method_outcome = "glm",
                      family_outcome = "poisson")
fit_oracle <- nonprob(outcome = y ~ z + x1,
                      data = transform(df_np, z = z[s_np]),
                      svydesign = design, method_outcome = "glm",
                      family_outcome = "poisson")
data.frame(
  estimator = c("naive MI (proxy z)", "nonprob_mc (cs)", "oracle MI (true z)"),
  estimate  = c(fit_naive$output$mean, fit$output$mean, fit_oracle$output$mean),
  SE        = c(fit_naive$output$SE,   fit$output$SE,   fit_oracle$output$SE),
  true_mean = mean(y)
)
#>            estimator estimate         SE true_mean
#> 1 naive MI (proxy z) 1.140502 0.03727161    1.3096
#> 2    nonprob_mc (cs) 1.276383 0.04637160    1.3096
#> 3 oracle MI (true z) 1.292406 0.10019637    1.3096
```

The correction matters most for **domain estimation**: the returned
object’s `svydesign` element is the updated design with the corrected
predictions stored in `.y_mc_hat`:

``` r
fit_nv <- nonprob_mc(data = df_np, outcome = y ~ mc(z, Pi) + x1,
                     svydesign = design, family_outcome = "poisson",
                     mc_method = "naive", se = FALSE)
svyby(~.y_mc_hat, ~z, fit_nv$svydesign, svymean)  # naive: attenuated
#>   z .y_mc_hat         se
#> 0 0 0.8127691 0.02416495
#> 1 1 1.6219869 0.06190835
svyby(~.y_mc_hat, ~z, fit$svydesign, svymean)     # corrected-score
#>   z .y_mc_hat         se
#> 0 0 0.7547027 0.02220236
#> 1 1 2.0428027 0.07708916
c(true_z0 = mean(y[z == 0]), true_z1 = mean(y[z == 1]))
#>   true_z0   true_z1
#> 0.7795672 2.1040532
```

## Misclassification probabilities estimated from a validation sample

In practice `Pi` is rarely known. If the true category is observed for a
**validation sample** (a subset of the non-probability sample, or an
independent sample with the same misclassification mechanism), pass it
through `validation` and drop `Pi` from `mc()`: the probabilities are
estimated by empirical proportions from the validation sample, and the
corrected-score variance then includes the validation uncertainty (and,
for an internal subsample, the covariance from the overlap with the
outcome fit). Here 300 rows of `df_np` are validated:

``` r
idx <- sample.int(nrow(df_np), 300)
fit_v <- nonprob_mc(
  data           = df_np,
  outcome        = y ~ mc(z) + x1,
  svydesign      = design,
  family_outcome = "poisson",
  mc_method      = "cs",
  validation     = list(z = z[s_np][idx], index = idx)   # internal
)
fit_v$outcome[[1]]$validation$Pi                        # estimated Pi
#>          [,1]       [,2]
#> [1,] 0.718232 0.05882353
#> [2,] 0.281768 0.94117647
rbind(known_Pi = unlist(fit$SE), estimated_Pi = unlist(fit_v$SE))
#>                    prob    nonprob
#> known_Pi     0.03926187 0.02467450
#> estimated_Pi 0.03870114 0.03495275
```

An external validation sample is given as
`validation = list(z = true, z_hat = proxy)`. It must come from the
**same population as the non-probability sample** (e.g. a validated part
of the same big-data source): the corrected score also uses the
prevalence of the true category, which is estimated from the validation
sample, and the prevalence in the probability sample or the general
population differs from that of `df_np` whenever selection into the
non-probability source is related to `z`. Both forms require
`mc_method = "cs"`, no `case_weights`, and **mismeasured** \>= 0.8.1.

The corrected score uses the prevalence of the true category given the
covariates. A single `pi_z`, or one estimated from the validation
sample, assumes that it does not depend on them; when it does (e.g. an
occupation whose share differs by region), the correction is biased.
Known covariate-dependent probabilities can be given per row of `data`
(`pi_z`, and `p01`/`p10` for a binary `z`). With a validation sample,
`prevalence_formula = ~ x1` (and `misclass_formula`) estimates them, and
their uncertainty enters `var_nonprob`. An external validation sample
then needs the covariates of the audited units:
`validation = mismeasured::validation_sample(z, z_hat, data = )`, which
also describes weighted or stratified audits.

## Details

The probability sample (`svydesign`) must carry the **true** category of
the `mc()` variable; the non-probability sample carries the proxy. The
misclassification matrix is given in the formula, `mc(z, Pi)`; for a
binary `z`, `p01`/`p10` can be given instead. The prevalence is given by
`pi_z`; without it, a single prevalence is estimated from the proxies
and its uncertainty enters the `"cs"` variance.

The variance is `var_prob` (design-based, from **survey**) plus
`var_nonprob` (the probability-sample prediction gradient propagated
through the method-specific coefficient covariance returned by
`vcov.mcglm()`). Optional `case_weights` are frequency weights for the
non-probability outcome fit and are handled by that covariance. With
`validation`, the corrected-score covariance is the validation-aware
sandwich of `mcglm()`, so `var_nonprob` also carries the uncertainty of
the estimated misclassification probabilities.

## Scope and roadmap

Mass imputation only (no IPW/DR), canonical links
(gaussian/binomial/poisson), K \>= 2 categories, misclassification
parameters known or estimated from a validation sample (corrected score
only), analytic or bootstrap variance. Planned: proxy-only probability
samples. See `PLAN.md` in the parent folder of the development repo for
the design rationale and theory references.

## References

- Akazawa, K., Kinukawa, N. and Nakamura, T. (1998). A note on the
  corrected score function adjusting for misclassification. *Journal of
  the Japan Statistical Society*, 28(1), 115–123.
  <https://doi.org/10.14490/jjss1995.28.115>.
- Battaglia, L., Christensen, T., Hansen, S. and Sacher, S. (2025).
  Inference for regression with variables generated by AI or machine
  learning. *arXiv preprint arXiv:2402.15585*.
  <https://doi.org/10.48550/arXiv.2402.15585>.
- Chrostowski, Ł., Chlebicki, P. and Beręsewicz, M. (2026). nonprobsvy:
  An R package for modern methods for non-probability surveys. *Journal
  of Statistical Software*, 117(2), 1–37.
  <https://doi.org/10.18637/jss.v117.i02>.
- Kim, J. K., Park, S., Chen, Y. and Wu, C. (2021). Combining
  non-probability and probability survey samples through mass
  imputation. *Journal of the Royal Statistical Society Series A:
  Statistics in Society*, 184(3), 941–963.
  <https://doi.org/10.1111/rssa.12696>.

## Funding

The package is developed by [OJALAB](https://github.com/OJALAB) within
the National Science Centre, Poland (NCN), OPUS 27 grant
2024/53/B/HS4/01580.
