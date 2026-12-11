test_that("cr_smc recovers latent R_t on aggregated cases and updates online", {
  skip_if_no_cr_lib()
  set.seed(101)

  gi <- c(0.25, 0.5, 0.25)
  delay <- c(0.35, 0.45, 0.2)
  t_len <- 28L
  true_rt <- c(rep(1.45, 14L), rep(0.75, 14L))
  hist0 <- c(25, 29, 34)
  inf <- cr_recurrence_simple(gi, rt = true_rt, history = hist0)
  mu <- cr_convolve(inf, delay)
  obs <- stats::rpois(t_len, mu)

  fit <- cr_smc(
    observations = obs,
    gi = gi,
    delay = delay,
    n_particles = 400L,
    sigma_local = 0.12,
    r0 = 1.4,
    history = hist0,
    nowcast_draws = 50L
  )
  expect_s3_class(fit, "cr_smc_fit")
  expect_true(is.finite(fit$log_lik))
  # Terminal ancestor-traced R_t matches terminal particle log R_t
  expect_equal(
    fit$rt_draws[1L, t_len, ],
    exp(fit$final_log_rt[1L, ]),
    tolerance = 1e-12
  )
  # Nowcast time dimension matches observation window 1..T
  expect_identical(dim(fit$nowcast_draws)[2L], t_len)
  rt_df <- as.data.frame(fit, variable = "rt")
  early_est <- mean(rt_df$mean[6:12])
  late_est <- mean(rt_df$mean[20:27])
  expect_gt(early_est, 1.15)
  expect_lt(late_est, 0.95)

  # Trailing NA forecast steps still resample terminal particles properly
  obs_fc <- c(obs, NA_real_, NA_real_)
  fit_fc <- cr_smc(
    observations = obs_fc,
    gi = gi,
    delay = delay,
    n_particles = 200L,
    sigma_local = 0.12,
    r0 = 1.4,
    history = hist0,
    ess_threshold = 0.01
  )
  expect_identical(fit_fc$n_times, t_len + 2L)
  expect_equal(
    fit_fc$rt_draws[1L, t_len + 2L, ],
    exp(fit_fc$final_log_rt[1L, ]),
    tolerance = 1e-12
  )

  # Online real-time update advances terminal state cleanly
  fit_a <- cr_smc(
    observations = obs[1:20],
    gi = gi,
    delay = delay,
    n_particles = 300L,
    sigma_local = 0.12,
    r0 = 1.4,
    history = hist0
  )
  fit_b <- cr_update(fit_a, obs[21:28])
  expect_identical(fit_b$n_times, 28L)
  expect_identical(dim(fit_b$nowcast_draws)[2L], 28L)
  expect_true(is.finite(fit_b$log_lik))
  rt_upd <- as.data.frame(fit_b, variable = "rt")
  expect_lt(mean(rt_upd$mean[22:28]), 0.98)
  expect_error(
    cr_update(fit_a, matrix(1, nrow = 2L, ncol = 3L)),
    "1 rows"
  )
})

test_that("cr_smc fits multi-strata reporting triangles and nowcasts", {
  skip_if_no_cr_lib()
  set.seed(202)

  S <- 2L
  t_len <- 20L
  gi <- c(0.3, 0.5, 0.2)
  delay <- c(0.25, 0.35, 0.25, 0.15)
  K <- cr_mixing_matrix(S, mixing = "assortative", epsilon = 0.1)
  rt_true <- rbind(rep(1.35, t_len), rep(0.9, t_len))
  h0 <- matrix(c(20, 30, 23, 29, 26, 28), nrow = S, ncol = 3L)
  inf <- cr_recurrence_simple(gi, rt = rt_true, history = h0, coupling = K)

  full_exp_tri <- cr_contributions(
    inf,
    delay,
    stop = t_len + length(delay) - 1L,
    indexing = "primary"
  )
  full_obs_tri <- array(
    stats::rpois(length(full_exp_tri), as.double(full_exp_tri)),
    dim = dim(full_exp_tri)
  )
  trunc_obs_tri <- cr_table_contributions(full_obs_tri, stop = t_len)

  fit_tri <- cr_smc(
    observations = trunc_obs_tri,
    gi = gi,
    delay = delay,
    obs_type = "triangle",
    n_particles = 400L,
    mixing = K,
    sigma_local = 0.08,
    r0 = c(1.3, 0.95),
    history = h0,
    nowcast_draws = 80L
  )
  expect_s3_class(fit_tri, "cr_smc_fit")
  rt_df <- as.data.frame(fit_tri, variable = "rt")
  s1_rt <- mean(rt_df$mean[rt_df$stratum == 1L & rt_df$time >= 8L])
  s2_rt <- mean(rt_df$mean[rt_df$stratum == 2L & rt_df$time >= 8L])
  expect_gt(s1_rt, s2_rt + 0.15)

  nc_df <- as.data.frame(
    fit_tri,
    variable = "nowcast",
    probs = c(0.05, 0.5, 0.95)
  )
  true_final <- apply(full_obs_tri, c(1L, 3L), sum)
  seen_so_far <- apply(trunc_obs_tri, c(1L, 3L), sum)
  # On the final day (where 75% of delay mass is not yet reported),
  # the posterior median nowcast exceeds the truncated count and tracks truth
  for (k in seq_len(S)) {
    row_k <- nc_df[nc_df$stratum == k & nc_df$time == t_len, ]
    expect_gt(row_k$q50, seen_so_far[k, t_len])
    expect_lte(row_k$q5, true_final[k, t_len] + 15)
    expect_gte(row_k$q95, true_final[k, t_len] - 15)
  }
})

test_that("cr_smc2 infers hyperparameter posterior and S3 summaries work", {
  skip_if_no_cr_lib()
  set.seed(303)

  gi <- c(0.3, 0.5, 0.2)
  delay <- c(0.5, 0.3, 0.2)
  t_len <- 22L
  hist0 <- c(30, 32, 35)
  inf <- cr_recurrence_simple(gi, rt = rep(1.15, t_len), history = hist0)
  obs <- stats::rpois(t_len, cr_convolve(inf, delay))

  fit2 <- cr_smc2(
    observations = obs,
    gi = gi,
    delay = delay,
    n_particles = 100L,
    n_param_particles = 24L,
    n_rejuvenate = 2L,
    prior_lower = c(0.0, 0.005, 0.95, 0.0),
    prior_upper = c(0.0, 0.35, 1.0, 0.0),
    proposal_sd = c(0.05, 0.04, 0.01, 0.05),
    r0 = 1.15,
    history = hist0,
    nowcast_draws = 40L
  )
  expect_s3_class(fit2, "cr_smc2_fit")
  expect_true(is.finite(fit2$log_evidence))
  # Fixed-bound parameters stay fixed even when custom proposal_sd is positive
  expect_identical(unique(fit2$theta_draws["sigma_global", ]), 0.0)
  expect_identical(unique(fit2$theta_draws["dispersion", ]), 0.0)
  summ <- summary(fit2, probs = c(0.025, 0.5, 0.975))
  expect_s3_class(summ$theta, "data.frame")
  expect_true(all(c("q2.5", "q50", "q97.5") %in% colnames(summ$theta)))
  summ_single <- summary(fit2, probs = 0.5)
  expect_true("q50" %in% colnames(summ_single$theta))
  # Constant R_t data favours small sigma_local well below the prior midpoint
  sigma_local_mean <- summ$theta$mean[summ$theta$parameter == "sigma_local"]
  expect_lt(sigma_local_mean, 0.16)
  expect_output(print(fit2), "cr_smc2_fit")
})

test_that("cr_smc2 expands inner particles on low acceptance", {
  skip_if_no_cr_lib()
  set.seed(404)

  gi <- c(0.3, 0.5, 0.2)
  delay <- c(0.5, 0.3, 0.2)
  t_len <- 18L
  hist0 <- c(25, 28, 30)
  inf <- cr_recurrence_simple(gi, rt = rep(1.2, t_len), history = hist0)
  obs <- stats::rpois(t_len, cr_convolve(inf, delay))

  fit_fixed <- cr_smc2(
    observations = obs,
    gi = gi,
    delay = delay,
    n_particles = 40L,
    max_particles = 40L,
    n_param_particles = 12L,
    n_rejuvenate = 2L,
    r0 = 1.2,
    history = hist0,
    nowcast_draws = 0L
  )
  expect_identical(fit_fixed$initial_n_particles, 40L)
  expect_identical(fit_fixed$n_particles, 40L)
  expect_identical(fit_fixed$n_expansions, 0L)
  expect_identical(dim(fit_fixed$rt_draws)[3L], 40L)

  # High min_accept_rate forces inner-particle expansion during PMMH sweeps
  fit_exp <- cr_smc2(
    observations = obs,
    gi = gi,
    delay = delay,
    n_particles = 40L,
    max_particles = 80L,
    min_accept_rate = 0.99,
    n_param_particles = 16L,
    n_rejuvenate = 2L,
    prior_lower = c(0.01, 0.01, 0.90, 0.0),
    prior_upper = c(0.15, 0.20, 1.00, 0.0),
    r0 = 1.2,
    history = hist0,
    nowcast_draws = 20L
  )
  expect_s3_class(fit_exp, "cr_smc2_fit")
  expect_identical(fit_exp$initial_n_particles, 40L)
  expect_gte(fit_exp$n_expansions, 1L)
  expect_identical(fit_exp$n_particles, 80L)
  expect_identical(dim(fit_exp$rt_draws)[3L], 80L)
  expect_identical(dim(fit_exp$final_log_rt)[2L], 80L)
  expect_true(is.finite(fit_exp$log_evidence))
  expect_true(is.finite(fit_exp$outer_ess))

  # Sequential cr_update inherits the expanded particle count cleanly
  upd <- cr_update(fit_exp, c(obs[17:18]))
  expect_identical(upd$n_particles, 80L)
  expect_identical(dim(upd$rt_draws)[3L], 80L)
})

test_that("cr_smc and cr_smc2 default to Negative Binomial and accept Poisson", {
  skip_if_no_cr_lib()
  set.seed(505)

  gi <- c(0.3, 0.5, 0.2)
  delay <- c(0.5, 0.3, 0.2)
  hist0 <- c(25, 28, 30)
  inf <- cr_recurrence_simple(gi, rt = rep(1.2, 16L), history = hist0)
  mu <- cr_convolve(inf, delay)
  obs <- stats::rnbinom(16L, mu = mu, size = 12)

  fit_nb <- cr_smc(
    observations = obs,
    gi = gi,
    delay = delay,
    n_particles = 100L,
    r0 = 1.2,
    history = hist0,
    nowcast_draws = 0L
  )
  expect_equal(fit_nb$model_spec$dispersion, 10.0)

  fit_pois <- cr_smc(
    observations = obs,
    gi = gi,
    delay = delay,
    n_particles = 100L,
    dispersion = 0.0,
    r0 = 1.2,
    history = hist0,
    nowcast_draws = 0L
  )
  expect_equal(fit_pois$model_spec$dispersion, 0.0)

  fit2_nb <- cr_smc2(
    observations = obs,
    gi = gi,
    delay = delay,
    n_particles = 40L,
    max_particles = 40L,
    n_param_particles = 12L,
    n_rejuvenate = 1L,
    r0 = 1.2,
    history = hist0,
    nowcast_draws = 0L
  )
  expect_true(all(fit2_nb$theta_draws["dispersion", ] >= 2.0))
  expect_true(all(fit2_nb$theta_draws["dispersion", ] <= 50.0))
  expect_gt(fit2_nb$model_spec$dispersion, 0.0)
})
