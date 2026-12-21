# nonprob_mc(): bootstrap variance (control_inf(var_method = "bootstrap"))

library(survey)

make_setup_b <- function(seed = 1, N = 20000, n_p = 600, n_v = 250) {
  set.seed(seed)
  x1 <- rnorm(N)
  z  <- rbinom(N, 1, 0.4)
  zh <- ifelse(z == 1, 1 - rbinom(N, 1, 0.15), rbinom(N, 1, 0.10))
  y  <- rbinom(N, 1, plogis(-0.5 + 0.8 * z + 0.7 * x1))
  s_np <- rbinom(N, 1, plogis(-3 + 0.5 * x1)) == 1
  df_np <- data.frame(y = y, z = zh, x1 = x1)[s_np, ]
  s_p <- sample.int(N, n_p)
  des <- svydesign(ids = ~1, weights = rep(N / n_p, n_p),
                   data = data.frame(z = z[s_p], x1 = x1[s_p]))
  idx <- sort(sample.int(nrow(df_np), n_v))
  ext <- which(!s_np)[seq_len(n_v)]
  list(df_np = df_np, des = des, N = N,
       Pi = matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2),
       totals = c("(Intercept)" = N, z = sum(z), x1 = sum(x1)),
       internal = list(z = z[s_np][idx], index = idx),
       external = list(z = z[ext], z_hat = zh[ext]))
}

boot_inf <- function(B = 30, ...)
  control_inf(var_method = "bootstrap", num_boot = B, ...)

test_that("the bootstrap adds resampled fits to design replicates", {
  s <- make_setup_b()
  Pi <- s$Pi
  args <- list(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
               svydesign = s$des, family_outcome = "binomial", pi_z = 0.4)
  fit_a <- do.call(nonprob_mc, args)
  set.seed(11)
  fit_b <- do.call(nonprob_mc, c(args, list(control_inference = boot_inf(40))))

  expect_equal(fit_b$output$mean, fit_a$output$mean)
  expect_equal(fit_b$output$SE^2, fit_b$SE$prob^2 + fit_b$SE$nonprob^2)
  expect_identical(fit_b$control$control_inference$var_method, "bootstrap")
  # var_prob: replicate variance of the design mean of the predictions;
  # the design replicates are drawn first
  set.seed(11)
  rd <- as.svrepdesign(fit_a$svydesign, type = "subbootstrap",
                       replicates = 40)
  expect_equal(fit_b$SE$prob^2,
               as.numeric(vcov(svymean(~.y_mc_hat, rd))))
  # same order of magnitude as the analytic variance
  expect_gt(fit_b$SE$nonprob / fit_a$SE$nonprob, 0.6)
  expect_lt(fit_b$SE$nonprob / fit_a$SE$nonprob, 1.6)

  # paired replicates of the whole estimator: percentile intervals
  expect_true(is.matrix(fit_b$boot_sample))
  expect_identical(dim(fit_b$boot_sample), c(40L, 1L))
  expect_identical(colnames(fit_b$boot_sample), "y")
  ci <- confint(fit_b)
  expect_equal(c(ci$lower_bound, ci$upper_bound),
               unname(quantile(fit_b$boot_sample[, 1], c(0.025, 0.975))))
})

test_that("replicates resample rows and refit with row-wise probabilities", {
  s <- make_setup_b(seed = 2)
  df <- s$df_np
  n <- nrow(df)
  rho <- plogis(-0.4 + 0.3 * df$x1)
  p01 <- rep(0.1, n)
  p10 <- 0.1 + 0.1 * (df$x1 > 0)
  B <- 8
  set.seed(3)
  fit <- nonprob_mc(data = df, outcome = y ~ mc(z) + x1, svydesign = s$des,
                    family_outcome = "binomial", p01 = p01, p10 = p10,
                    pi_z = rho, control_inference = boot_inf(B))
  # redraw: design replicates, then the row resamples; the row-wise
  # probabilities travel with their rows
  set.seed(3)
  invisible(as.svrepdesign(fit$svydesign, type = "subbootstrap",
                           replicates = B))
  d <- weights(s$des)
  est <- vapply(seq_len(B), function(b) {
    i <- sample.int(n, n, replace = TRUE)
    m <- mismeasured::mcglm(y ~ mc(z) + x1, data = df[i, ],
                            family = "binomial", method = "cs",
                            p01 = p01[i], p10 = p10[i], pi_z = rho[i])
    pr <- predict(m, newdata = s$des$variables, type = "response",
                  method = "cs")
    sum(d * pr) / sum(d)
  }, numeric(1))
  expect_equal(fit$SE$nonprob^2, var(est), tolerance = 1e-8)
})

test_that("validation samples are resampled and re-estimated", {
  s <- make_setup_b(seed = 4)
  base <- list(data = s$df_np, outcome = y ~ mc(z) + x1, svydesign = s$des,
               family_outcome = "binomial")
  vals <- list(
    internal = s$internal,
    external = s$external,
    external_strata = mismeasured::validation_sample(
      s$external$z, s$external$z_hat, strata = "z_hat",
      weights = ifelse(s$external$z_hat == 1, 40, 60)),
    internal_weighted = mismeasured::validation_sample(
      s$internal$z, index = s$internal$index,
      weights = rep(2, length(s$internal$z))))
  for (nm in names(vals)) {
    a <- c(base, list(validation = vals[[nm]]))
    fit_a <- suppressWarnings(do.call(nonprob_mc, a))
    set.seed(5)
    fit_b <- suppressWarnings(do.call(nonprob_mc, c(a, list(
      control_inference = boot_inf(30)))))
    expect_equal(fit_b$output$mean, fit_a$output$mean, info = nm)
    expect_true(is.finite(fit_b$SE$nonprob) && fit_b$SE$nonprob > 0,
                info = nm)
    expect_gt(fit_b$SE$nonprob / fit_a$SE$nonprob, 0.5)
    expect_lt(fit_b$SE$nonprob / fit_a$SE$nonprob, 2)
  }
  # a prevalence model is refitted in every replicate
  set.seed(5)
  fit_p <- suppressWarnings(nonprob_mc(
    data = s$df_np, outcome = y ~ mc(z) + x1, svydesign = s$des,
    family_outcome = "binomial", validation = s$internal,
    prevalence_formula = ~ x1, control_inference = boot_inf(20)))
  expect_true(is.finite(fit_p$SE$nonprob) && fit_p$SE$nonprob > 0)
})

test_that(".resample_validation keeps audited rows and strata", {
  # internal: every copy of an audited row is audited
  vi <- mismeasured::validation_sample(c(1, 0, 1), index = c(2, 5, 7))
  r <- .resample_validation(vi, c(5, 5, 1, 7, 3))
  expect_identical(r$index, c(1L, 2L, 4L))
  expect_equal(as.numeric(as.character(r$z)), c(0, 0, 1))
  # external: resampled within the proxy strata, with its covariates
  set.seed(6)
  ve <- mismeasured::validation_sample(
    rep(0:1, 10), rep(0:1, each = 10), strata = "z_hat",
    data = data.frame(x1 = 1:20))
  r <- .resample_validation(ve, NULL)
  expect_identical(as.vector(table(r$z_hat)), c(10L, 10L))
  expect_equal(r$data$x1 > 10, r$z_hat == 1 | r$z_hat == "1")
  # user strata
  vu <- mismeasured::validation_sample(
    rep(0:1, 10), rep(0:1, 10), strata = rep(c("a", "b"), each = 10),
    weights = rep(5, 20))
  r <- .resample_validation(vu, NULL)
  expect_identical(as.vector(table(r$strata)), c(10L, 10L))
  # an audit drawn by Poisson sampling gets a random size
  vp <- mismeasured::validation_sample(rep(0:1, 10), rep(0:1, 10),
                                       weights = rep(5, 20),
                                       sampling = "poisson")
  sizes <- replicate(20, .resample_validation(vp, NULL)$n)
  expect_gt(length(unique(sizes)), 1L)
})

test_that("EM prevalence, frequency weights and BCM are bootstrapped", {
  s <- make_setup_b(seed = 7)
  Pi <- s$Pi
  set.seed(8)
  fit_em <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                       svydesign = s$des, family_outcome = "binomial",
                       control_inference = boot_inf(20))
  expect_true(is.finite(fit_em$SE$nonprob) && fit_em$SE$nonprob > 0)

  # frequency weights: a row of weight w counts as w units
  df_w <- s$df_np[seq(1, nrow(s$df_np), by = 2), ]
  w <- rep(c(1, 2), length.out = nrow(df_w))
  set.seed(8)
  fit_w <- nonprob_mc(data = df_w, outcome = y ~ mc(z, Pi) + x1,
                      svydesign = s$des, family_outcome = "binomial",
                      pi_z = 0.4, case_weights = w,
                      control_inference = boot_inf(20))
  expect_true(is.finite(fit_w$SE$nonprob) && fit_w$SE$nonprob > 0)

  set.seed(8)
  fit_bcm <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                        svydesign = s$des, family_outcome = "binomial",
                        pi_z = 0.4, mc_method = "bcm",
                        control_inference = boot_inf(20))
  expect_true(is.finite(fit_bcm$SE$nonprob) && fit_bcm$SE$nonprob > 0)
})

test_that("population totals: no design part, replicates of the estimate", {
  s <- make_setup_b(seed = 9)
  Pi <- s$Pi
  set.seed(10)
  fit <- nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
                    pop_totals = s$totals, family_outcome = "gaussian",
                    pi_z = 0.4, control_inference = boot_inf(25))
  expect_identical(fit$SE$prob, 0)
  expect_identical(dim(fit$boot_sample), c(25L, 1L))
  expect_equal(fit$SE$nonprob^2, var(fit$boot_sample[, 1]))
  # a nonlinear link: replicates of the plug-in estimate
  df_b <- transform(s$df_np, y = as.integer(y > 0))
  set.seed(10)
  fit_b <- suppressWarnings(nonprob_mc(
    data = df_b, outcome = y ~ mc(z, Pi) + x1, pop_totals = s$totals,
    family_outcome = "binomial", pi_z = 0.4,
    control_inference = boot_inf(10)))
  expect_true(all(fit_b$boot_sample > 0 & fit_b$boot_sample < 1))
  fit_p <- suppressWarnings(nonprob_mc(
    data = df_b, outcome = y ~ mc(z, Pi) + x1, pop_totals = s$totals,
    family_outcome = "poisson", pi_z = 0.4,
    control_inference = boot_inf(10)))
  expect_true(all(fit_p$boot_sample > 0))
})

test_that("other replicate designs give survey's variance, no pairs", {
  s <- make_setup_b(seed = 12)
  Pi <- s$Pi
  args <- list(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
               svydesign = s$des, family_outcome = "binomial", pi_z = 0.4)
  fit_a <- do.call(nonprob_mc, args)
  fit_j <- do.call(nonprob_mc, c(args, list(
    control_inference = boot_inf(10, rep_type = "JK1"))))
  expect_null(fit_j$boot_sample)
  rd <- as.svrepdesign(fit_a$svydesign, type = "JK1")
  expect_equal(fit_j$SE$prob^2, as.numeric(vcov(svymean(~.y_mc_hat, rd))))

  fit_k <- do.call(nonprob_mc, c(args, list(
    control_inference = boot_inf(10, keep_boot = FALSE))))
  expect_null(fit_k$boot_sample)

  # unit case weights, a user mc_control and a control list without cores
  ci <- boot_inf(10)
  ci$cores <- NULL
  set.seed(16)
  fit_u <- do.call(nonprob_mc, c(args, list(
    case_weights = rep(1, nrow(s$df_np)),
    mc_control = mismeasured::control_mc(on_no_root = "error"),
    control_inference = ci)))
  set.seed(16)
  fit_0 <- do.call(nonprob_mc, c(args, list(control_inference = boot_inf(10))))
  expect_equal(fit_u$SE, fit_0$SE)

  fit_n <- do.call(nonprob_mc, c(args, list(
    control_inference = boot_inf(10), se = FALSE)))
  expect_true(is.na(fit_n$output$SE))
  expect_null(fit_n$boot_sample)

  expect_error(do.call(nonprob_mc, c(args, list(
    control_inference = boot_inf(1)))), "num_boot")
  msgs <- capture_messages(do.call(nonprob_mc, c(args, list(
    control_inference = boot_inf(5), verbose = TRUE))))
  expect_true(any(grepl("^Bootstrap: refitting mcglm in 5 replicates", msgs)))
})

test_that("replicates that cannot be fitted are dropped", {
  s <- make_setup_b(seed = 13)
  Pi <- s$Pi
  args <- list(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
               svydesign = s$des, family_outcome = "binomial", pi_z = 0.4)
  # the fit predicts twice; then every other replicate fails
  calls <- 0L
  local_mocked_bindings(predict = function(...) {
    calls <<- calls + 1L
    if (calls > 2L && calls %% 2L == 1L) stop("no prediction")
    stats::predict(...)
  })
  expect_warning(fit <- do.call(nonprob_mc, c(args, list(
    control_inference = boot_inf(10)))),
    "5 of 10 bootstrap replicates could not be fitted")
  expect_identical(nrow(fit$boot_sample), 5L)

  calls <- 0L
  local_mocked_bindings(predict = function(...) {
    calls <<- calls + 1L
    if (calls > 2L) stop("no prediction")
    stats::predict(...)
  })
  expect_error(do.call(nonprob_mc, c(args, list(
    control_inference = boot_inf(10)))), "fewer than two replicates")

  # a replicate whose mcglm() fit fails
  fits <- 0L
  mcglm_real <- mismeasured::mcglm
  local_mocked_bindings(predict = stats::predict, mcglm = function(...) {
    fits <<- fits + 1L
    if (fits > 1L) stop("no fit")
    mcglm_real(...)
  })
  expect_error(do.call(nonprob_mc, c(args, list(
    control_inference = boot_inf(10)))), "fewer than two replicates")
  expect_identical(fits, 11L)
})

test_that("the result does not depend on the number of cores", {
  skip_on_cran()
  skip_on_os("windows")
  s <- make_setup_b(seed = 14)
  Pi <- s$Pi
  run <- function(cores) {
    set.seed(15)
    nonprob_mc(data = s$df_np, outcome = y ~ mc(z, Pi) + x1,
               svydesign = s$des, family_outcome = "binomial", pi_z = 0.4,
               control_inference = boot_inf(12, cores = cores))
  }
  f1 <- run(1)
  f2 <- run(2)
  expect_identical(f1$SE, f2$SE)
  expect_identical(f1$boot_sample, f2$boot_sample)
})
