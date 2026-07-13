# nonprobsvyMC 0.1.0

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
  corrected-score linearization `var_nonprob` assembled from
  `sandwich::bread()`/`meat()` of the outcome fit.
* Supports binary and multicategory (K >= 3) misclassified covariates
  with known misclassification parameters.
