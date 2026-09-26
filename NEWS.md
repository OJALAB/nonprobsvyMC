# nonprobsvyMC 0.1.0

* New `validation` argument of `nonprob_mc()`: misclassification
  probabilities estimated from a validation sample that observes both the
  true category and its proxy, either external (`list(z = , z_hat = )`,
  independent of `data`) or internal (`list(z = , index = )`, a simple
  random subsample of the rows of `data`, which stay in the outcome fit
  through their proxies). `Pi` and `pi_z` are estimated by empirical
  proportions (factor levels are recoded against the training levels) and
  the corrected-score coefficient covariance from mismeasured's
  validation-aware `vcov.mcglm()` -- the sandwich with the extra
  `(n / n_V) D Sigma_eta D'` term and, for internal validation, the overlap
  terms `Gamma D' + D Gamma'` -- is propagated to `var_nonprob`. Requires
  `mc_method = "cs"`, unit `case_weights` and mismeasured (>= 0.7.1); the
  fitted object records the validation type,
  size and the estimated probabilities in `fit$outcome[[1]]$validation`.

* The reported confidence interval now uses `control_inference$alpha`
  (default 0.05), as in `nonprob()`, instead of a fixed 95% level.

* `nonprob_mc()` now accepts known population totals or means instead of a
  probability sample: new `pop_totals` and `pop_means` arguments (validated
  as in `nonprobsvy::nonprob()`, with `pop_means` requiring `pop_size`).
  The point estimate is the plug-in `linkinv(psi' * pop_totals / N)` and
  the variance keeps only the outcome-model component (`var_prob = 0`);
  without misclassification this reproduces `nonprob()`'s glm MI results.
  Exact for `gaussian`; for `binomial`/`poisson` a warning notes the
  additional approximation bias of plugging means into a nonlinear link.

* Corrected `var_nonprob` for frequency-weighted outcome fits by propagating
  the probability-sample prediction gradient through `vcov.mcglm()`; results
  for unweighted fits are unchanged.

* Factor `mc()` variables: `nonprob_mc()` now recodes the probability
  sample against the non-probability sample's factor levels (requires
  the level-aware `mc_parse_formula()` from mismeasured 0.7.0), so a
  reordered level set in `svydesign$variables` no longer mis-aligns
  categories, and mixed coding (factor in one sample, integers in the
  other) is an error.

* Initial version: `nonprob_mc()`, a mass-imputation estimator of the
  population mean with a misclassification-corrected outcome model
  (`mismeasured::mcglm()`; naive/BCA/BCM/CS via `mc_method`), returning
  `nonprob`-class objects compatible with the `nonprobsvy` methods
  (`print`, `summary`, `confint`, `nobs`, `weights`, `pop_size`).
* Analytic variance: design-based `var_prob` from **survey** plus the
  outcome-model linearization `var_nonprob` based on the method-specific
  coefficient covariance of the outcome fit.
* Supports binary and multicategory (K >= 3) misclassified covariates
  with known misclassification parameters.
