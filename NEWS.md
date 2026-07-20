# nonprobsvyMC 0.1.0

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
