# nonprob_mc(): covariate-dependent misclassification probabilities (known
# per row, or estimated from a validation sample with prevalence_formula /
# misclass_formula), validation_sample() objects, and the prevalence
# estimated from the proxies.

library(survey)

# binary z whose prevalence depends on x1 (dep = TRUE) or not
make_setup_x <- function(seed = 1, dep = TRUE, N = 30000, n_p = 800,
                         n_v = 400) {
  set.seed(seed)
  x1 <- rnorm(N)
  rho <- if (dep) plogis(-0.5 + x1) else rep(0.4, N)
  z  <- rbinom(N, 1, rho)
  p01 <- 0.10; p10 <- 0.15
  zh <- ifelse(z == 1, 1 - rbinom(N, 1, p10), rbinom(N, 1, p01))
  y  <- rbinom(N, 1, plogis(-0.5 + 0.8 * z + 0.7 * x1))
  s_np <- rbinom(N, 1, plogis(-2.5 + 0.5 * x1)) == 1
  df_np <- data.frame(y = y, z = zh, x1 = x1)[s_np, ]
  s_p <- sample.int(N, n_p)
  des <- svydesign(ids = ~1, weights = rep(N / n_p, n_p),
                   data = data.frame(z = z[s_p], x1 = x1[s_p]))
  idx <- sort(sample.int(nrow(df_np), n_v))
  ext <- which(!s_np)[seq_len(n_v)]
  list(df_np = df_np, des = des, ybar = mean(y), rho_np = rho[s_np],
       Pi = matrix(c(1 - p01, p01, p10, 1 - p10), 2, 2),
       internal = list(z = z[s_np][idx], index = idx),
       external = list(z = z[ext], z_hat = zh[ext],
                       x = data.frame(x1 = x1[ext])))
}

# probability-sample prediction gradient G_P (layout z, 1, x1; logit link)
grad_P_bin <- function(des, psi) {
  v <- des$variables
  xi <- cbind(v$z, 1, v$x1)
  w <- weights(des)
  colSums(w * binomial()$mu.eta(as.numeric(xi %*% psi)) * xi) / sum(w)
}

expect_matches_mcglm <- function(fit, m) {
  psi <- coef(m, method = "cs")
  expect_equal(unname(fit$outcome[[1]]$coefficients), unname(psi),
               tolerance = 1e-8)
  G <- grad_P_bin(fit$svydesign, psi)
  expect_equal(fit$SE$nonprob^2,
               as.numeric(t(G) %*% vcov(m, method = "cs") %*% G),
               tolerance = 1e-8)
}

test_that("known per-row probabilities are passed to mcglm()", {
  s <- make_setup_x()
  Pi <- s$Pi
  rho <- s$rho_np
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                    svydesign = s$des, family_outcome = "binomial",
                    pi_z = rho)
  m <- mismeasured::mcglm(y ~ mc(z, Pi) + x1, data = s$df_np,
                          family = "binomial", method = c("naive", "cs"),
                          pi_z = rho)
  expect_matches_mcglm(fit, m)
  expect_lt(abs(fit$output$mean - s$ybar), 4 * fit$output$SE)

  # per-row p01/p10/pi_z without a matrix give the same fit
  n <- nrow(s$df_np)
  fit_p <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                      svydesign = s$des, family_outcome = "binomial",
                      p01 = rep(Pi[2, 1], n), p10 = rep(Pi[1, 2], n),
                      pi_z = rho)
  expect_equal(fit_p$output, fit$output, tolerance = 1e-10)
  expect_equal(fit_p$SE, fit$SE, tolerance = 1e-10)

  # a single prevalence gives a different (constant-prevalence) fit
  fit_c <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                      svydesign = s$des, family_outcome = "binomial",
                      pi_z = mean(rho))
  expect_gt(abs(fit_c$output$mean - fit$output$mean), 1e-4)
})

test_that("prevalence and misclassification models from an internal validation list", {
  s <- make_setup_x(seed = 2)
  v <- s$internal
  # the constant-prevalence fit triggers mcglm()'s covariate check
  expect_warning(
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1, svydesign = s$des,
               family_outcome = "binomial", validation = v),
    "prevalence_formula")
  for (cfg in list(list(p = ~ x1, m = NULL), list(p = NULL, m = ~ x1),
                   list(p = ~ x1, m = ~ x1))) {
    warns <- character()
    fit <- withCallingHandlers(
      nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                 svydesign = s$des, family_outcome = "binomial",
                 validation = v, prevalence_formula = cfg$p,
                 misclass_formula = cfg$m),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    # a prevalence model removes mcglm()'s covariate warnings; a
    # misclassification model alone leaves the prevalence constant
    if (is.null(cfg$p))
      expect_true(any(grepl("prevalence_formula does not", warns)))
    else
      expect_length(warns, 0L)
    m <- suppressWarnings(
      mismeasured::mcglm(y ~ mc(z) + x1, data = s$df_np,
                         family = "binomial", method = c("naive", "cs"),
                         validation = v, prevalence_formula = cfg$p,
                         misclass_formula = cfg$m))
    expect_matches_mcglm(fit, m)
    vi <- fit$outcome[[1]]$validation
    expect_equal(vi$type, "internal")
    expect_equal(vi$n, 400L)
    expect_null(vi$Pi)
    expect_null(vi$pi_z)
    expect_identical(vi$prevalence_formula, cfg$p)
    expect_identical(vi$misclass_formula, cfg$m)
    expect_length(fit$outcome[[1]]$model_fitted$misclass$pi_z,
                  nrow(s$df_np))
  }
  expect_match(fit$estimator_method,
               "internal validation, n_V = 400, prevalence ~x1, misclassification ~x1",
               fixed = TRUE)
  expect_lt(abs(fit$output$mean - s$ybar), 4 * fit$output$SE)
})

test_that("an external validation_sample() carries the model covariates", {
  s <- make_setup_x(seed = 3)
  e <- s$external
  vs <- mismeasured::validation_sample(e$z, e$z_hat, data = e$x)
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                    svydesign = s$des, family_outcome = "binomial",
                    validation = vs, prevalence_formula = ~ x1)
  m <- mismeasured::mcglm(y ~ mc(z) + x1, data = s$df_np,
                          family = "binomial", method = c("naive", "cs"),
                          validation = vs, prevalence_formula = ~ x1)
  expect_matches_mcglm(fit, m)
  expect_equal(fit$outcome[[1]]$validation$type, "external")
  expect_equal(fit$outcome[[1]]$validation$n, 400L)
  expect_match(fit$estimator_method, "external validation, n_V = 400",
               fixed = TRUE)
})

test_that("validation_sample() objects reproduce the list form for a simple random sample", {
  s <- make_setup_x(seed = 4, dep = FALSE)
  e <- s$external
  v <- s$internal
  pairs <- list(
    internal = list(v, mismeasured::validation_sample(v$z, index = v$index)),
    external = list(e[c("z", "z_hat")],
                    mismeasured::validation_sample(e$z, e$z_hat)))
  for (type in names(pairs)) {
    fit_l <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                        svydesign = s$des, family_outcome = "binomial",
                        validation = pairs[[type]][[1]])
    fit_o <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                        svydesign = s$des, family_outcome = "binomial",
                        validation = pairs[[type]][[2]])
    expect_equal(fit_o$output, fit_l$output, tolerance = 1e-8)
    expect_equal(fit_o$SE, fit_l$SE, tolerance = 1e-8)
    vo <- fit_o$outcome[[1]]$validation
    vl <- fit_l$outcome[[1]]$validation
    expect_equal(vo$type, type)
    expect_equal(vo$n, vl$n)
    expect_equal(unname(vo$Pi), unname(vl$Pi), tolerance = 1e-12)
    expect_equal(unname(vo$pi_z), unname(vl$pi_z), tolerance = 1e-12)
  }
})

test_that("misclassification inputs are checked", {
  s <- make_setup_x(seed = 5, dep = FALSE)
  Pi <- s$Pi
  v <- s$internal
  vs <- mismeasured::validation_sample(v$z, index = v$index)
  run <- function(...)
    nonprob_mc(data = s$df_np, svydesign = s$des,
               family_outcome = "binomial", ...)
  expect_error(run(outcome = y ~ mc(z, Pi) + x1, prevalence_formula = ~ x1),
               "supply `validation`")
  expect_error(run(outcome = y ~ mc(z) + x1, validation = v,
                   prevalence_formula = ~ x1, pi_z = 0.4),
               "omit the matrix in mc\\(\\) and p01, p10 and pi_z")
  expect_error(run(outcome = y ~ mc(z, Pi) + x1, validation = vs),
               "omit the matrix in mc\\(\\)")
  expect_error(run(outcome = y ~ mc(z) + x1, validation = vs, p01 = 0.1),
               "omit the matrix in mc\\(\\)")
  expect_error(run(outcome = y ~ mc(z) + x1, validation = v,
                   prevalence_formula = z ~ x1),
               "one-sided")
  expect_error(run(outcome = y ~ mc(z) + x1, validation = v,
                   mc_control = list(variance = "conditional")),
               "control_mc")
  expect_error(run(outcome = y ~ mc(z) + x1, validation = v, mc_method = "bca",
                   prevalence_formula = ~ x1),
               "only with mc_method = \"cs\"")
})

test_that("mc_control is passed to mcglm()", {
  s <- make_setup_x(seed = 6)
  v <- s$internal
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                    svydesign = s$des, family_outcome = "binomial",
                    validation = v, prevalence_formula = ~ x1)
  fit_c <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z) + x1,
                      svydesign = s$des, family_outcome = "binomial",
                      validation = v, prevalence_formula = ~ x1,
                      mc_control = mismeasured::control_mc(
                        variance = "conditional"))
  expect_equal(fit_c$output$mean, fit$output$mean, tolerance = 1e-10)
  expect_lt(fit_c$SE$nonprob, fit$SE$nonprob)
  expect_identical(fit_c$outcome[[1]]$model_fitted$call$mc_control,
                   quote(mc_control))
  expect_null(fit$outcome[[1]]$model_fitted$call$mc_control)
})

test_that("a prevalence estimated from the proxies enters the cs variance", {
  s <- make_setup_x(seed = 7, dep = FALSE)
  Pi <- s$Pi
  fit_em <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                       svydesign = s$des, family_outcome = "binomial")
  mis <- fit_em$outcome[[1]]$model_fitted$misclass
  expect_true(mis$pi_em)
  # the same prevalence treated as known: same estimate, smaller variance
  fit_kn <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                       svydesign = s$des, family_outcome = "binomial",
                       pi_z = mis$pi_z)
  expect_equal(fit_em$output$mean, fit_kn$output$mean, tolerance = 1e-8)
  expect_equal(fit_em$SE$prob, fit_kn$SE$prob, tolerance = 1e-8)
  expect_gt(fit_em$SE$nonprob, fit_kn$SE$nonprob)
})
