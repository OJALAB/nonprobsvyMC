# nonprob_mc(): misclassification probabilities estimated from a validation
# sample (external / internal), with the corrected-score variance of
# mismeasured's validation-aware vcov.mcglm() propagated to var_nonprob.

library(survey)

make_setup_v <- function(seed = 1, N = 30000, n_p = 800, K = 2, n_v = 300) {
  set.seed(seed)
  x1 <- rnorm(N)
  if (K == 2) {
    Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
    z  <- rbinom(N, 1, 0.4)
    eta <- 0.8 * z - 0.5 + 0.7 * x1
  } else {
    Pi <- matrix(c(0.90, 0.06, 0.04,
                   0.08, 0.85, 0.07,
                   0.05, 0.05, 0.90), 3, 3)
    z  <- sample(0:2, N, TRUE, c(0.3, 0.4, 0.3))
    eta <- c(0, 0.8, -0.5)[z + 1] - 0.2 + 0.4 * x1
  }
  z_hat <- vapply(z, function(zz) sample(0:(K - 1), 1, prob = Pi[, zz + 1]),
                  0L)
  y <- rpois(N, exp(eta))
  s_np  <- rbinom(N, 1, plogis(-2.5 + 0.5 * x1)) == 1
  df_np <- data.frame(y = y, z = z_hat, x1 = x1)[s_np, ]
  s_p   <- sample.int(N, n_p)
  des   <- svydesign(ids = ~1, weights = rep(N / n_p, n_p),
                     data = data.frame(z = z[s_p], x1 = x1[s_p]))
  idx   <- sample.int(nrow(df_np), n_v)
  ext   <- which(!s_np)[seq_len(n_v)]
  list(df_np = df_np, des = des, Pi = Pi, K = K, ybar = mean(y),
       z_np = z[s_np], N = N,
       internal = list(z = z[s_np][idx], index = idx),
       external = list(z = z[ext], z_hat = z_hat[ext]))
}

# empirical (Pi, pi_z) from a validation sample, as in the theory
empirical_probs <- function(z, z_hat, K) {
  B <- matrix(tabulate(z_hat + 1L + K * z, nbins = K * K), K, K) / length(z)
  pi <- colSums(B)
  list(Pi = sweep(B, 2, pi, "/"), pi_z = if (K == 2) pi[2] else pi)
}

# probability-sample prediction gradient G_P (K = 2 layout: z, 1, x1)
grad_P <- function(des, psi, K = 2) {
  v <- des$variables
  xi <- if (K == 2) cbind(v$z, 1, v$x1)
        else cbind(v$z == 1, v$z == 2, 1, v$x1)
  w <- weights(des)
  colSums(w * poisson()$mu.eta(as.numeric(xi %*% psi)) * xi) / sum(w)
}

test_that("internal and external validation propagate the validation-aware CS covariance", {
  s <- make_setup_v()
  for (type in c("internal", "external")) {
    v <- s[[type]]
    fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      mc_method = "cs", validation = v)
    z_hat_v <- if (type == "internal") s$df_np$z[v$index] else v$z_hat
    pr <- empirical_probs(v$z, z_hat_v, 2)

    # same plug-in probabilities, no validation: same point estimate,
    # smaller (conditional) variance
    Pi_hat <- pr$Pi
    fit0 <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi_hat) + x1,
                       svydesign = s$des, family_outcome = "poisson",
                       mc_method = "cs", pi_z = pr$pi_z)
    expect_equal(fit$output$mean, fit0$output$mean, tolerance = 1e-10)
    expect_equal(fit$SE$prob, fit0$SE$prob, tolerance = 1e-10)
    expect_gt(fit$SE$nonprob, fit0$SE$nonprob)

    # var_nonprob = G_P' V_psi G_P with mismeasured's validation vcov
    m <- mismeasured::mcglm(y ~ mc(z) + x1, data = s$df_np,
                            family = "poisson", method = c("naive", "cs"),
                            Pi = pr$Pi, pi_z = pr$pi_z, validation = v)
    G <- grad_P(s$des, coef(m, method = "cs"))
    expect_equal(fit$SE$nonprob^2,
                 as.numeric(t(G) %*% vcov(m, method = "cs") %*% G),
                 tolerance = 1e-10)
    expect_equal(unname(fit$outcome[[1]]$coefficients),
                 unname(coef(m, method = "cs")), tolerance = 1e-10)

    # bookkeeping
    vi <- fit$outcome[[1]]$validation
    expect_equal(vi$type, type)
    expect_equal(vi$n, 300L)
    expect_equal(unname(vi$Pi), pr$Pi, tolerance = 1e-12)
    expect_equal(unname(vi$pi_z), unname(pr$pi_z), tolerance = 1e-12)
    expect_equal(fit$outcome[[1]]$model_fitted$validation$type, type)
    expect_match(fit$estimator_method,
                 paste0("cs; ", type, " validation, n_V = 300"))
    expect_output(print(fit), paste0(type, " validation"))
    expect_lt(abs(fit$output$mean - s$ybar), 4 * fit$output$SE)
  }
})

test_that("supplied probabilities must equal the validation estimates", {
  s <- make_setup_v()
  v <- s$internal
  pr <- empirical_probs(v$z, s$df_np$z[v$index], 2)
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                    svydesign = s$des, family_outcome = "poisson",
                    validation = v)
  # matching values are accepted (inside mc() and as p01/p10)
  Pi_hat <- pr$Pi
  fit_a <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi_hat) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      pi_z = pr$pi_z, validation = v)
  fit_f <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      p01 = Pi_hat[2, 1], p10 = Pi_hat[1, 2],
                      validation = v)
  expect_equal(fit_a$output, fit$output, tolerance = 1e-12)
  expect_equal(fit_f$output, fit$output, tolerance = 1e-12)
  # the true Pi is not the empirical estimate
  Pi <- s$Pi
  expect_error(
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
               svydesign = s$des, family_outcome = "poisson",
               validation = v),
    "estimated from the validation sample")
  expect_error(
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
               svydesign = s$des, family_outcome = "poisson",
               pi_z = 0.4, validation = v),
    "estimated from the validation sample")
})

test_that("validation requires the corrected score and unit case weights", {
  s <- make_setup_v()
  v <- s$internal
  for (m in c("naive", "bca", "bcm"))
    expect_error(
      nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                 svydesign = s$des, family_outcome = "poisson",
                 mc_method = m, validation = v),
      "only with mc_method = \"cs\"")
  expect_error(
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
               svydesign = s$des, family_outcome = "poisson",
               case_weights = rep(2, nrow(s$df_np)), validation = v),
    "case_weights")
  # unit case weights are fine and give the unweighted result
  fit_w <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      case_weights = rep(1, nrow(s$df_np)), validation = v)
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                    svydesign = s$des, family_outcome = "poisson",
                    validation = v)
  expect_equal(fit_w$output, fit$output, tolerance = 1e-12)
})

test_that("malformed validation lists are rejected with clear messages", {
  s <- make_setup_v()
  v <- s$internal
  n <- nrow(s$df_np)
  run <- function(val)
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
               svydesign = s$des, family_outcome = "poisson",
               validation = val)
  expect_error(run(list(z = v$z)), "must be a list with elements")
  # `$` partial matching must not turn a forgotten `z` into the proxy
  expect_error(run(list(z_hat = s$external$z_hat)),
               "must be a list with elements")
  expect_error(run(list(z_hat = s$external$z_hat, index = v$index)),
               "must be a list with elements")
  expect_error(run(list(z = v$z, index = v$index, z_hat = v$z)),
               "must be a list with elements")
  expect_error(run(list(v$z, v$index)), "must be a list with elements")
  expect_error(run(list(z = v$z, index = rep(1L, length(v$z)))),
               "distinct row numbers")
  expect_error(run(list(z = v$z, index = v$index + n)), "distinct row numbers")
  expect_error(run(list(z = v$z, index = v$index[-1])), "distinct row numbers")
  expect_error(run(list(z = v$z + 5, index = v$index)), "integer codes")
  expect_error(run(list(z = c(NA, v$z[-1]), index = v$index)), "integer codes")
  expect_error(run(list(z = factor(v$z), index = v$index)),
               "factor/character but 'z' is integer-coded")
  expect_error(run(list(z = rep(0L, length(v$z)), index = v$index)),
               "Every true category")
  expect_error(run(list(z = v$z, z_hat = v$z[-1])), "same length")
  expect_error(run(list(z = 1L, z_hat = 0L)), "at least two")
})

test_that("factor-coded mc() variables recode the validation sample against the training levels", {
  s <- make_setup_v(seed = 3)
  lev <- c("no", "yes")
  df_f  <- transform(s$df_np, z = factor(lev[z + 1], levels = lev))
  des_f <- s$des
  des_f$variables$z <- factor(lev[des_f$variables$z + 1], levels = lev)
  v_int <- s$internal
  v_f   <- list(z = lev[v_int$z + 1], index = v_int$index)   # character
  fit_i <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      validation = v_int)
  fit_f <- nonprob_mc(data = df_f, outcome = y ~ mc(z) + x1,
                      svydesign = des_f, family_outcome = "poisson",
                      validation = v_f)
  expect_equal(fit_f$output, fit_i$output, tolerance = 1e-10)
  expect_equal(fit_f$SE, fit_i$SE, tolerance = 1e-10)
  expect_equal(dimnames(fit_f$outcome[[1]]$validation$Pi), list(lev, lev))
  # reversed factor order in the validation sample is recoded, not trusted
  v_rev <- list(z = factor(lev[v_int$z + 1], levels = rev(lev)),
                index = v_int$index)
  fit_r <- nonprob_mc(data = df_f, outcome = y ~ mc(z) + x1,
                      svydesign = des_f, family_outcome = "poisson",
                      validation = v_rev)
  expect_equal(fit_r$output, fit_i$output, tolerance = 1e-10)
  # external validation with character codes
  v_ext <- list(z = lev[s$external$z + 1], z_hat = lev[s$external$z_hat + 1])
  fit_e <- nonprob_mc(data = df_f, outcome = y ~ mc(z) + x1,
                      svydesign = des_f, family_outcome = "poisson",
                      validation = v_ext)
  fit_e0 <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                       svydesign = s$des, family_outcome = "poisson",
                       validation = s$external)
  expect_equal(fit_e$output, fit_e0$output, tolerance = 1e-10)
  expect_error(
    nonprob_mc(data = df_f, outcome = y ~ mc(z) + x1, svydesign = des_f,
               family_outcome = "poisson",
               validation = list(z = c("maybe", v_f$z[-1]), index = v_int$index)),
    "not among the levels")
  expect_error(
    nonprob_mc(data = df_f, outcome = y ~ mc(z) + x1, svydesign = des_f,
               family_outcome = "poisson", validation = v_int),
    "integer-coded but 'z' is a factor")
  expect_error(
    nonprob_mc(data = df_f, outcome = y ~ mc(z) + x1, svydesign = des_f,
               family_outcome = "poisson",
               validation = list(z = rep("yes", length(v_int$z)),
                                 index = v_int$index)),
    "must occur in validation\\$z; missing: no")
  # a validation_sample() object with labels: the estimates keep them
  fit_o <- nonprob_mc(data = df_f, outcome = y ~ mc(z) + x1,
                      svydesign = des_f, family_outcome = "poisson",
                      validation = mismeasured::validation_sample(
                        v_f$z, index = v_f$index))
  expect_equal(fit_o$output, fit_f$output, tolerance = 1e-10)
  expect_equal(dimnames(fit_o$outcome[[1]]$validation$Pi), list(lev, lev))
})

test_that("multicategory (K = 3) validation works and matches mismeasured", {
  s <- make_setup_v(seed = 5, K = 3, n_v = 400)
  v <- s$internal
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                    svydesign = s$des, family_outcome = "poisson",
                    validation = v)
  pr <- empirical_probs(v$z, s$df_np$z[v$index], 3)
  m <- mismeasured::mcglm(y ~ mc(z) + x1, data = s$df_np,
                          family = "poisson", method = c("naive", "cs"),
                          Pi = pr$Pi, pi_z = pr$pi_z, validation = v)
  G <- grad_P(s$des, coef(m, method = "cs"), K = 3)
  expect_equal(fit$SE$nonprob^2,
               as.numeric(t(G) %*% vcov(m, method = "cs") %*% G),
               tolerance = 1e-10)
  expect_equal(unname(fit$outcome[[1]]$validation$pi_z), unname(pr$pi_z))
  expect_length(fit$outcome[[1]]$validation$pi_z, 3L)
  expect_lt(abs(fit$output$mean - s$ybar), 4 * fit$output$SE)
})

test_that("control_inference$alpha sets the reported confidence level", {
  s <- make_setup_v()
  fit95 <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      validation = s$internal)
  fit90 <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      validation = s$internal,
                      control_inference = nonprobsvy::control_inf(alpha = 0.1))
  expect_equal(fit95$output, fit90$output)
  expect_equal(unname(unlist(fit95$confidence_interval)),
               fit95$output$mean + c(-1, 1) * qnorm(0.975) * fit95$output$SE)
  expect_equal(unname(unlist(fit90$confidence_interval)),
               fit90$output$mean + c(-1, 1) * qnorm(0.95) * fit90$output$SE)
  expect_error(
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
               svydesign = s$des, family_outcome = "poisson",
               validation = s$internal,
               control_inference = list(alpha = 2)),
    "alpha")
})

test_that("validation works with known population totals", {
  s <- make_setup_v(seed = 7)
  v <- s$external
  pop_totals <- c("(Intercept)" = s$N, z = 0.4 * s$N,
                  x1 = sum(s$des$variables$x1) * s$N / nrow(s$des$variables))
  fit <- suppressWarnings(
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
               pop_totals = pop_totals, family_outcome = "poisson",
               validation = v))
  pr <- empirical_probs(v$z, v$z_hat, 2)
  m <- mismeasured::mcglm(y ~ mc(z) + x1, data = s$df_np,
                          family = "poisson", method = c("naive", "cs"),
                          Pi = pr$Pi, pi_z = pr$pi_z, validation = v)
  xi_bar <- unname(pop_totals[c("z", "(Intercept)", "x1")]) / s$N
  psi <- coef(m, method = "cs")
  G <- poisson()$mu.eta(sum(xi_bar * psi)) * xi_bar
  expect_equal(fit$SE$prob, 0)
  expect_equal(fit$SE$nonprob^2,
               as.numeric(t(G) %*% vcov(m, method = "cs") %*% G),
               tolerance = 1e-10)
})
