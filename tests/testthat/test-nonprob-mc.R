# nonprob_mc(): point estimation, variance, nonprob-class compatibility

library(survey)

make_setup <- function(seed = 1, N = 50000, n_p = 1000, K = 2) {
  set.seed(seed)
  x1 <- rnorm(N)
  if (K == 2) {
    Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
    z  <- rbinom(N, 1, 0.4)
    z_hat <- ifelse(z == 1, 1 - rbinom(N, 1, 0.15), rbinom(N, 1, 0.10))
    eta <- 0.8 * z - 0.5 + 0.7 * x1
  } else {
    Pi <- matrix(c(0.90, 0.06, 0.04,
                   0.08, 0.85, 0.07,
                   0.05, 0.05, 0.90), 3, 3)
    z  <- sample(0:2, N, TRUE, c(0.3, 0.4, 0.3))
    z_hat <- vapply(z, function(zz) sample(0:2, 1, prob = Pi[, zz + 1]), 0L)
    eta <- c(0, 0.8, -0.5)[z + 1] - 0.2 + 0.4 * x1
  }
  y <- rpois(N, exp(eta))
  s_np  <- rbinom(N, 1, plogis(-2.5 + 0.5 * x1)) == 1
  df_np <- data.frame(y = y, z = z_hat, x1 = x1)[s_np, ]
  s_p   <- sample.int(N, n_p)
  des   <- svydesign(ids = ~1, weights = rep(N / n_p, n_p),
                     data = data.frame(z = z[s_p], x1 = x1[s_p]))
  list(df_np = df_np, des = des, Pi = Pi, ybar = mean(y),
       pi_z = if (K == 2) 0.4 else c(0.3, 0.4, 0.3))
}

test_that("nonprob_mc reproduces the manual public-API pipeline (binary)", {
  s <- make_setup()
  Pi <- s$Pi
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                    svydesign = s$des, family_outcome = "poisson",
                    mc_method = "cs")

  # manual pipeline (as in the mismeasured POC)
  m  <- mismeasured::mcglm(y ~ mc(z, Pi) + x1, data = s$df_np,
                           family = "poisson", method = c("naive", "cs"),
                           Pi = Pi)
  pr <- predict(m, newdata = s$des$variables, type = "response",
                method = "cs")
  des_upd <- update(s$des, .p = pr)
  mn <- svymean(~.p, des_upd)
  expect_equal(fit$output$mean, as.numeric(mn), tolerance = 1e-10)
  expect_equal(fit$SE$prob^2, as.numeric(attr(mn, "var")), tolerance = 1e-10)

  B <- sandwich::bread(m, method = "cs")
  S <- sandwich::meat(m, method = "cs")
  w <- weights(s$des)
  xi <- cbind(s$des$variables$z, 1, s$des$variables$x1)
  G <- colSums(w * poisson()$mu.eta(as.numeric(xi %*% coef(m))) * xi) / sum(w)
  v_former <- as.numeric(t(G) %*% B %*% S %*% t(B) %*% G) / nobs(m)
  V_psi <- stats::vcov(m, method = "cs")
  v_vcov <- as.numeric(t(G) %*% V_psi %*% G)
  expect_equal(v_vcov, v_former, tolerance = 1e-10)
  expect_equal(fit$SE$nonprob^2, v_vcov, tolerance = 1e-10)

  # sanity: corrected estimate is close to the truth; z-coefficient is
  # de-attenuated relative to the naive fit
  expect_lt(abs(fit$output$mean - s$ybar), 4 * fit$output$SE)
  co <- fit$outcome[[1]]$model_fitted$coefficients
  expect_gt(co$cs[1], co$naive[1])
})

test_that("frequency weights use the fitted method covariance", {
  s <- make_setup(seed = 11, N = 10000, n_p = 500)
  Pi <- s$Pi
  case_weights <- rep(1:3, length.out = nrow(s$df_np))

  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                    svydesign = s$des, family_outcome = "poisson",
                    mc_method = "cs",
                    case_weights = case_weights)
  model <- fit$outcome[[1]]$model_fitted
  xi <- cbind(s$des$variables$z, 1, s$des$variables$x1)
  eta <- as.numeric(xi %*% coef(model, method = "cs"))
  w <- weights(s$des)
  G <- colSums(w * poisson()$mu.eta(eta) * xi) / sum(w)
  V_psi <- stats::vcov(model, method = "cs")
  expected <- as.numeric(t(G) %*% V_psi %*% G)

  expect_equal(fit$SE$nonprob^2, expected, tolerance = 1e-10)
  expect_equal(fit$case_weights, as.numeric(case_weights))

  B <- sandwich::bread(model, method = "cs")
  S <- sandwich::meat(model, method = "cs")
  former <- as.numeric(t(G) %*% B %*% S %*% t(B) %*% G) / nobs(model)
  expect_false(isTRUE(all.equal(expected, former, tolerance = 1e-8)))
})

test_that("nonprobsvy S3 methods work on the returned object", {
  s <- make_setup()
  Pi <- s$Pi
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                    svydesign = s$des, family_outcome = "poisson")
  expect_s3_class(fit, "nonprob")
  expect_output(print(fit), "mass imputation")
  expect_output(print(fit), "mcglm \\(poisson, cs\\)")
  expect_output(print(summary(fit)), "outcome residuals")
  ci <- confint(fit)
  expect_true(ci$lower_bound < fit$output$mean &&
              fit$output$mean < ci$upper_bound)
  expect_equal(unname(nobs(fit)), c(1000, nrow(s$df_np)))
  expect_equal(nonprobsvy::pop_size(fit), sum(weights(s$des)))
})

test_that("multicategory (K = 3) works end to end", {
  s <- make_setup(seed = 4, K = 3)
  Pi <- s$Pi
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                    svydesign = s$des, family_outcome = "poisson",
                    mc_method = "cs", pi_z = s$pi_z)
  expect_true(is.finite(fit$output$mean) && is.finite(fit$output$SE))
  expect_lt(abs(fit$output$mean - s$ybar), 4 * fit$output$SE)
  expect_length(fit$outcome[[1]]$coefficients, 4L)  # gamma1, gamma2, alpha0, alpha1
})

test_that("mc_method selects the estimator; se = FALSE skips variance", {
  s <- make_setup()
  Pi <- s$Pi
  fit_n <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      mc_method = "naive", se = FALSE)
  fit_c <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      mc_method = "cs", se = FALSE)
  expect_false(fit_n$output$mean == fit_c$output$mean)
  expect_true(is.na(fit_n$output$SE))
})

test_that("informative errors on bad input", {
  s <- make_setup()
  Pi <- s$Pi
  expect_error(nonprob_mc(data = s$df_np, outcome = y ~ z + x1,
                          svydesign = s$des, family_outcome = "poisson"),
               "mc\\(\\) term")
  des_noz <- svydesign(ids = ~1, weights = rep(1, 50),
                       data = data.frame(x1 = rnorm(50)))
  expect_error(nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                          svydesign = des_noz, family_outcome = "poisson"),
               "TRUE category")
  expect_error(nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                          svydesign = "not a design",
                          family_outcome = "poisson"),
               "svydesign")
  # the matrix comes from mc() only: a missing one is named, and it is
  # not combined with p01/p10
  expect_error(nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi_typo) + x1,
                          svydesign = s$des, family_outcome = "poisson"),
               "`Pi_typo` in mc\\(\\) was not found")
  expect_error(nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                          svydesign = s$des, family_outcome = "poisson",
                          p01 = 0.2),
               "not both")
  expect_error(nonprob_mc(data = s$df_np, outcome = "y ~ mc(z, Pi) + x1",
                          svydesign = s$des, family_outcome = "poisson"),
               "must be a formula")
  expect_error(nonprob_mc(data = as.list(s$df_np),
                          outcome = y ~ mc(z, Pi) + x1,
                          svydesign = s$des, family_outcome = "poisson"),
               "must be a data.frame")
  # the probability sample's categories must be those of the proxy
  des_k <- s$des
  des_k$variables$z[1] <- 2L
  expect_error(nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                          svydesign = des_k, family_outcome = "poisson"),
               "categories outside 0, ..., K-1")
})

test_that("factor mc() variable: consistent coding enforced, levels aligned", {
  s <- make_setup(seed = 8)
  Pi <- s$Pi
  df_f <- s$df_np
  df_f$z <- factor(df_f$z, levels = 0:1, labels = c("no", "yes"))
  des_f <- s$des
  des_f$variables$z <- factor(des_f$variables$z, levels = 0:1,
                              labels = c("no", "yes"))

  fit_f <- nonprob_mc(data = df_f, outcome = y ~ mc(z, Pi) + x1,
                      svydesign = des_f, family_outcome = "poisson",
                      mc_method = "cs")
  fit_i <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                      svydesign = s$des, family_outcome = "poisson",
                      mc_method = "cs")
  expect_equal(fit_f$output$mean, fit_i$output$mean, tolerance = 1e-10)
  expect_equal(fit_f$output$SE, fit_i$output$SE, tolerance = 1e-10)

  # probability sample with a REORDERED level set must still align
  des_r <- des_f
  des_r$variables$z <- factor(as.character(des_f$variables$z),
                              levels = c("yes", "no"))
  fit_r <- nonprob_mc(data = df_f, outcome = y ~ mc(z, Pi) + x1,
                      svydesign = des_r, family_outcome = "poisson",
                      mc_method = "cs")
  expect_equal(fit_r$output$mean, fit_f$output$mean, tolerance = 1e-10)

  # mixed coding (factor in one sample, integer in the other) errors
  expect_error(
    nonprob_mc(data = df_f, outcome = y ~ mc(z, Pi) + x1,
               svydesign = s$des, family_outcome = "poisson"),
    "a factor/character in 'data' but integer-coded")
  expect_error(
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
               svydesign = des_f, family_outcome = "poisson"),
    "integer-coded in 'data' but a factor/character")
})
