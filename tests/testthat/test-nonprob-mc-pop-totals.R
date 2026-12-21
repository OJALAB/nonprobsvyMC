# nonprob_mc() with known population totals / means instead of svydesign

library(survey)

# population with a misclassified binary z; gaussian and poisson outcomes
make_pop_setup <- function(seed = 2, N = 50000) {
  set.seed(seed)
  x1 <- rnorm(N)
  z  <- rbinom(N, 1, 0.4)
  z_hat <- ifelse(z == 1, 1 - rbinom(N, 1, 0.15), rbinom(N, 1, 0.10))
  Pi  <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2)
  eta <- 0.8 * z - 0.5 + 0.7 * x1
  y_g <- eta + rnorm(N)
  y_p <- rpois(N, exp(eta))
  s_np <- rbinom(N, 1, plogis(-2.5 + 0.5 * x1)) == 1
  pop_totals <- c("(Intercept)" = N, z = sum(z), x1 = sum(x1))
  pop_means  <- c(z = mean(z), x1 = mean(x1))
  list(N = N, Pi = Pi, pop_totals = pop_totals, pop_means = pop_means,
       ybar_g = mean(y_g), ybar_p = mean(y_p),
       df_g = data.frame(y = y_g, z = z_hat, x1 = x1)[s_np, ],
       df_p = data.frame(y = y_p, z = z_hat, x1 = x1)[s_np, ],
       pop = data.frame(z = z, x1 = x1))
}

test_that("gaussian with pop_totals matches the manual plug-in estimator", {
  s <- make_pop_setup()
  Pi <- s$Pi
  fit <- nonprob_mc(data = s$df_g, outcome = y ~ mc(z, Pi) + x1,
                    pop_totals = s$pop_totals,
                    family_outcome = "gaussian", mc_method = "cs")

  m <- mismeasured::mcglm(y ~ mc(z, Pi) + x1, data = s$df_g,
                          family = "gaussian", method = c("naive", "cs"),
                          Pi = Pi)
  # xi layout is (z, intercept, x1); identity link => linear in totals
  xi_bar <- unname(s$pop_totals[c("z", "(Intercept)", "x1")]) / s$N
  expect_equal(fit$output$mean, sum(coef(m, method = "cs") * xi_bar),
               tolerance = 1e-10)

  # identity link: plug-in equals the population mean of predictions,
  # i.e. the svydesign estimator with the full population as the
  # probability sample (weights 1)
  des_pop <- svydesign(ids = ~1, weights = rep(1, s$N), data = s$pop)
  fit_des <- nonprob_mc(data = s$df_g, outcome = y ~ mc(z, Pi) + x1,
                        svydesign = des_pop,
                        family_outcome = "gaussian", mc_method = "cs")
  expect_equal(fit$output$mean, fit_des$output$mean, tolerance = 1e-10)
  expect_lt(abs(fit$output$mean - s$ybar_g), 4 * fit$output$SE)

  # variance: var_prob = 0, var_nonprob = xi_bar' V_psi xi_bar
  expect_identical(fit$SE$prob, 0)
  V <- stats::vcov(m, method = "cs")
  expect_equal(fit$SE$nonprob^2,
               as.numeric(t(xi_bar) %*% V %*% xi_bar), tolerance = 1e-10)
  expect_equal(fit$output$SE, sqrt(fit$SE$nonprob^2), tolerance = 1e-12)
})

test_that("pop_means + pop_size is equivalent to pop_totals", {
  s <- make_pop_setup(seed = 5)
  Pi <- s$Pi
  fit_t <- nonprob_mc(data = s$df_g, outcome = y ~ mc(z, Pi) + x1,
                      pop_totals = s$pop_totals,
                      family_outcome = "gaussian")
  fit_m <- nonprob_mc(data = s$df_g, outcome = y ~ mc(z, Pi) + x1,
                      pop_means = s$pop_means, pop_size = s$N,
                      family_outcome = "gaussian")
  expect_equal(fit_t$output$mean, fit_m$output$mean, tolerance = 1e-10)
  expect_equal(fit_t$output$SE, fit_m$output$SE, tolerance = 1e-10)
  expect_equal(fit_m$pop_size, s$N)

  # extra/unordered names in pop_totals are tolerated and realigned
  tot_shuffled <- c(s$pop_totals["(Intercept)"], junk = 99,
                    s$pop_totals[c("x1", "z")])
  fit_s <- nonprob_mc(data = s$df_g, outcome = y ~ mc(z, Pi) + x1,
                      pop_totals = tot_shuffled,
                      family_outcome = "gaussian")
  expect_equal(fit_s$output$mean, fit_t$output$mean, tolerance = 1e-10)
})

test_that("nonlinear families work but warn about plug-in bias", {
  s <- make_pop_setup(seed = 7)
  Pi <- s$Pi
  expect_warning(
    fit <- nonprob_mc(data = s$df_p, outcome = y ~ mc(z, Pi) + x1,
                      pop_totals = s$pop_totals,
                      family_outcome = "poisson", mc_method = "cs"),
    "bias")
  m <- mismeasured::mcglm(y ~ mc(z, Pi) + x1, data = s$df_p,
                          family = "poisson", method = c("naive", "cs"),
                          Pi = Pi)
  xi_bar <- unname(s$pop_totals[c("z", "(Intercept)", "x1")]) / s$N
  eta_bar <- sum(coef(m, method = "cs") * xi_bar)
  expect_equal(fit$output$mean, exp(eta_bar), tolerance = 1e-10)
  G <- poisson()$mu.eta(eta_bar) * xi_bar
  V <- stats::vcov(m, method = "cs")
  expect_equal(fit$SE$nonprob^2, as.numeric(t(G) %*% V %*% G),
               tolerance = 1e-10)
  expect_identical(fit$SE$prob, 0)

  # binomial path runs and warns too
  df_b <- s$df_p
  df_b$y <- as.integer(df_b$y > 0)
  expect_warning(
    fit_b <- nonprob_mc(data = df_b, outcome = y ~ mc(z, Pi) + x1,
                        pop_totals = s$pop_totals,
                        family_outcome = "binomial"),
    "bias")
  expect_true(fit_b$output$mean > 0 && fit_b$output$mean < 1)
  expect_true(is.finite(fit_b$output$SE))
})

test_that("returned object is nonprob-compatible in totals mode", {
  s <- make_pop_setup(seed = 3)
  Pi <- s$Pi
  fit <- nonprob_mc(data = s$df_g, outcome = y ~ mc(z, Pi) + x1,
                    pop_totals = s$pop_totals,
                    family_outcome = "gaussian")
  expect_s3_class(fit, "nonprob")
  expect_null(fit$svydesign)
  expect_equal(fit$prob_size, 0L)
  expect_equal(unname(nobs(fit)), c(0, nrow(s$df_g)))
  expect_equal(nonprobsvy::pop_size(fit), s$N)
  expect_true(fit$pop_size_fixed)
  expect_equal(names(fit$pop_totals), c("(Intercept)", "z", "x1"))
  expect_output(print(fit), "mass imputation")
  ci <- confint(fit)
  expect_true(ci$lower_bound < fit$output$mean &&
              fit$output$mean < ci$upper_bound)
})

test_that("population-quantity arguments are validated as in nonprobsvy", {
  s <- make_pop_setup(seed = 9)
  Pi <- s$Pi
  f <- y ~ mc(z, Pi) + x1
  d <- s$df_g

  expect_error(nonprob_mc(data = d, outcome = f, pop_totals = s$pop_totals,
                          pop_means = s$pop_means, pop_size = s$N,
                          family_outcome = "gaussian"),
               "not both")
  expect_error(nonprob_mc(data = d, outcome = f, pop_means = s$pop_means,
                          family_outcome = "gaussian"),
               "`pop_size` argument must be supplied")
  expect_error(nonprob_mc(data = d, outcome = f, pop_means = s$pop_means,
                          pop_size = -1,
                          family_outcome = "gaussian"),
               "positive numeric scalar")
  expect_error(nonprob_mc(data = d, outcome = f, pop_means = s$pop_means,
                          pop_size = nrow(d) - 1,
                          family_outcome = "gaussian"),
               "smaller than sample size")
  expect_error(nonprob_mc(data = d, outcome = f,
                          pop_totals = unname(s$pop_totals),
                          family_outcome = "gaussian"),
               "\\(Intercept\\)")
  expect_error(nonprob_mc(data = d, outcome = f,
                          pop_totals = s$pop_totals[c("z", "(Intercept)",
                                                      "x1")],
                          family_outcome = "gaussian"),
               "first element")
  expect_error(nonprob_mc(data = d, outcome = f,
                          pop_totals = s$pop_totals[c("(Intercept)", "z")],
                          family_outcome = "gaussian"),
               "different names")
  expect_error(nonprob_mc(data = d, outcome = f,
                          family_outcome = "gaussian"),
               "must be provided")
  expect_error(nonprob_mc(data = d, outcome = f,
                          pop_totals = as.matrix(s$pop_totals),
                          family_outcome = "gaussian"),
               "`pop_totals` argument must be a vector")
  expect_error(nonprob_mc(data = d, outcome = f,
                          pop_means = as.matrix(s$pop_means),
                          pop_size = s$N, family_outcome = "gaussian"),
               "`pop_means` argument must be a vector")
  expect_error(nonprob_mc(data = d, outcome = f,
                          pop_means = unname(s$pop_means),
                          pop_size = s$N, family_outcome = "gaussian"),
               "named numeric vector")
  expect_error(nonprob_mc(data = d, outcome = f,
                          pop_totals = replace(s$pop_totals, 1, 0),
                          family_outcome = "gaussian"),
               "must be a positive number")
  des <- svydesign(ids = ~1, weights = rep(1, 50),
                   data = s$pop[1:50, ])
  expect_error(nonprob_mc(data = d, outcome = f, svydesign = des,
                          pop_totals = s$pop_totals,
                          family_outcome = "gaussian"),
               "not both")
})

test_that("a factor mc() variable uses the model.matrix dummy name", {
  s <- make_pop_setup(seed = 4)
  Pi <- s$Pi
  df_f <- transform(s$df_g, z = factor(c("no", "yes")[z + 1],
                                       levels = c("no", "yes")))
  fit_i <- nonprob_mc(data = s$df_g, outcome = y ~ mc(z, Pi) + x1,
                      pop_totals = s$pop_totals, family_outcome = "gaussian",
                      pi_z = 0.4)
  tot_f <- s$pop_totals
  names(tot_f)[names(tot_f) == "z"] <- "zyes"
  fit_f <- nonprob_mc(data = df_f, outcome = y ~ mc(z, Pi) + x1,
                      pop_totals = tot_f, family_outcome = "gaussian",
                      pi_z = 0.4)
  expect_equal(fit_f$output, fit_i$output, tolerance = 1e-10)
  expect_error(nonprob_mc(data = df_f, outcome = y ~ mc(z, Pi) + x1,
                          pop_totals = s$pop_totals,
                          family_outcome = "gaussian", pi_z = 0.4),
               "missing: zyes")
})

test_that("multicategory (K = 3) totals use z1, ..., z(K-1) names", {
  set.seed(13)
  N  <- 30000
  x1 <- rnorm(N)
  Pi <- matrix(c(0.90, 0.06, 0.04,
                 0.08, 0.85, 0.07,
                 0.05, 0.05, 0.90), 3, 3)
  z  <- sample(0:2, N, TRUE, c(0.3, 0.4, 0.3))
  z_hat <- vapply(z, function(zz) sample(0:2, 1, prob = Pi[, zz + 1]), 0L)
  y  <- c(0, 0.8, -0.5)[z + 1] - 0.2 + 0.4 * x1 + rnorm(N)
  s_np <- rbinom(N, 1, plogis(-2.5 + 0.5 * x1)) == 1
  d <- data.frame(y = y, z = z_hat, x1 = x1)[s_np, ]
  tot <- c("(Intercept)" = N, z1 = sum(z == 1), z2 = sum(z == 2),
           x1 = sum(x1))

  fit <- nonprob_mc(data = d, outcome = y ~ mc(z, Pi) + x1,
                    pop_totals = tot, family_outcome = "gaussian",
                    mc_method = "cs",
                    pi_z = c(0.3, 0.4, 0.3))
  expect_true(is.finite(fit$output$mean) && is.finite(fit$output$SE))
  expect_lt(abs(fit$output$mean - mean(y)), 4 * fit$output$SE)

  expect_error(nonprob_mc(data = d, outcome = y ~ mc(z, Pi) + x1,
                          pop_totals = c("(Intercept)" = N, z = sum(z),
                                         x1 = sum(x1)),
                          family_outcome = "gaussian",
                          pi_z = c(0.3, 0.4, 0.3)),
               "z1")
})
