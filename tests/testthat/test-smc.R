test_that("cr_compose_delays chains discrete PMFs", {
  skip_if_no_cr_lib()

  d1 <- c(0.4, 0.6)
  d2 <- c(0.3, 0.5, 0.2)
  composed <- cr_compose_delays(list(d1, d2))
  expected <- c(0.12, 0.38, 0.38, 0.12)
  expect_equal(composed, expected, tolerance = 1e-12)

  m1 <- matrix(c(0.4, 0.8, 0.6, 0.2), nrow = 2L, ncol = 2L)
  m2 <- matrix(c(0.5, 0.25, 0.5, 0.75), nrow = 2L, ncol = 2L)
  composed_s2 <- cr_compose_delays(list(m1, m2), n_strata = 2L)
  expect_identical(dim(composed_s2), c(2L, 3L))
  expect_equal(composed_s2[1L, ], c(0.2, 0.5, 0.3), tolerance = 1e-12)
  expect_equal(composed_s2[2L, ], c(0.2, 0.65, 0.15), tolerance = 1e-12)
})

test_that("cr_smc recovers latent R_t on NB cases and updates online", {
  skip_if_no_cr_lib()
  set.seed(101)

  gi <- c(0.25, 0.5, 0.25)
  delay <- c(0.35, 0.45, 0.2)
  t_len <- 28L
  true_rt <- c(rep(1.45, 14L), rep(0.75, 14L))
  hist0 <- c(25, 29, 34)
  inf <- cr_recurrence_simple(gi, rt = true_rt, history = hist0)
  mu <- cr_convolve(inf, delay)
  obs <- stats::rnbinom(t_len, mu = mu, size = 15)

  fit <- cr_smc(
    observations = obs,
    gi = gi,
    delay = delay,
    n_particles = 400L,
    sigma_local = 0.12,
    dispersion = 15.0,
    r0 = 1.4,
    history = hist0,
    nowcast_draws = 50L
  )
  expect_s3_class(fit, "cr_smc_fit")
  expect_true(is.finite(fit$log_lik))
  # Terminal ancestor-traced R_t matches terminal particle log R_t
  expect_identical(dim(fit$final_log_rt), c(1L, 1L, 400L))
  expect_equal(
    fit$rt_draws[1L, t_len, ],
    exp(fit$final_log_rt[1L, 1L, ]),
    tolerance = 1e-12
  )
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
    exp(fit_fc$final_log_rt[1L, 1L, ]),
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

test_that("cr_smc supports delay chains, truncation, AR(p), and DOW", {
  skip_if_no_cr_lib()
  set.seed(151)

  gi <- c(0.25, 0.5, 0.25)
  pre_delay <- c(0.4, 0.6)
  rep_delay <- c(0.3, 0.5, 0.2)
  full_delay <- cr_compose_delays(list(pre_delay, rep_delay))
  t_len <- 24L
  hist0 <- c(25, 29, 34)
  inf <- cr_recurrence_simple(
    gi,
    rt = c(rep(1.4, 12L), rep(0.8, 12L)),
    history = hist0
  )
  dow_true <- c(1.2, 1.15, 1.05, 1.05, 1.1, 0.75, 0.7)
  exp_rep <- cr_convolve(inf, full_delay, history = hist0) *
    dow_true[((seq_len(t_len) - 1L) %% 7L) + 1L]
  trunc_pmf <- c(0.25, 0.35, 0.25, 0.15)
  age_vec <- rev(seq_len(t_len)) - 1L
  q_obs <- vapply(
    age_vec,
    function(a) sum(trunc_pmf[seq_len(min(a + 1L, length(trunc_pmf)))]),
    numeric(1L)
  )
  obs <- stats::rnbinom(t_len, mu = exp_rep * q_obs, size = 15)

  fit_c <- cr_smc(
    observations = obs,
    gi = gi,
    delay = list(pre_delay, rep_delay),
    truncation = trunc_pmf,
    dow_effect = dow_true,
    start_dow = 1L,
    n_particles = 250L,
    sigma_local = 0.08,
    phi = c(1.15, -0.20),
    dispersion = 15.0,
    r0 = 1.3,
    history = hist0,
    nowcast_draws = 80L
  )
  expect_s3_class(fit_c, "cr_smc_fit")
  expect_identical(dim(fit_c$final_log_rt), c(1L, 2L, 250L))
  expect_gt(mean(fit_c$nowcast_draws[1L, t_len, ]), obs[t_len])

  fit_part <- cr_smc(
    observations = obs[1:18],
    gi = gi,
    delay = list(pre_delay, rep_delay),
    dow_effect = dow_true,
    start_dow = 2L,
    n_particles = 120L,
    phi = c(1.15, -0.20),
    dispersion = 15.0,
    r0 = 1.3,
    history = hist0,
    nowcast_draws = 0L
  )
  fit_upd <- cr_update(fit_part, obs[19:24])
  expected_next <- ((2L - 1L + 18L) %% 7L) + 1L
  expect_identical(fit_part$model_spec$next_start_dow, expected_next)
  expect_identical(
    fit_upd$model_spec$next_start_dow,
    ((expected_next - 1L + 6L) %% 7L) + 1L
  )
})

test_that("cr_smc fits multi-strata triangles with chain and nowcast", {
  skip_if_no_cr_lib()
  set.seed(202)

  S <- 2L
  t_len <- 20L
  gi <- c(0.3, 0.5, 0.2)
  pre_d <- c(0.4, 0.6)
  delay <- c(0.25, 0.35, 0.25, 0.15)
  K <- cr_mixing_matrix(S, mixing = "assortative", epsilon = 0.1)
  rt_true <- rbind(rep(1.35, t_len), rep(0.9, t_len))
  h0 <- matrix(c(20, 30, 23, 29, 26, 28), nrow = S, ncol = 3L)
  inf <- cr_recurrence_simple(gi, rt = rt_true, history = h0, coupling = K)
  onsets <- cr_convolve(inf, pre_d, history = h0)

  full_exp_tri <- cr_contributions(
    onsets,
    delay,
    stop = t_len + length(delay) - 1L,
    indexing = "primary"
  )
  full_obs_tri <- array(
    stats::rnbinom(
      length(full_exp_tri), mu = as.double(full_exp_tri), size = 18
    ),
    dim = dim(full_exp_tri)
  )
  trunc_obs_tri <- cr_table_contributions(full_obs_tri, stop = t_len)

  fit_tri <- cr_smc(
    observations = trunc_obs_tri,
    gi = gi,
    delay = list(pre_d, delay),
    obs_type = "triangle",
    n_particles = 400L,
    mixing = K,
    sigma_local = 0.08,
    dispersion = 18.0,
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
  for (k in seq_len(S)) {
    row_k <- nc_df[nc_df$stratum == k & nc_df$time == t_len, ]
    expect_gt(row_k$q50, seen_so_far[k, t_len])
    expect_lte(row_k$q5, true_final[k, t_len] + 25)
    expect_gte(row_k$q95, true_final[k, t_len] - 25)
  }

  expect_error(
    cr_smc(
      observations = trunc_obs_tri,
      gi = gi,
      delay = delay,
      obs_type = "triangle",
      truncation = c(0.5, 0.5)
    ),
    "truncation"
  )
})

test_that("cr_smc2 infers hyperparameters, DOW, and supports proposals", {
  skip_if_no_cr_lib()
  set.seed(303)

  gi <- c(0.3, 0.5, 0.2)
  delay <- c(0.5, 0.3, 0.2)
  t_len <- 28L
  hist0 <- c(30, 32, 35)
  inf <- cr_recurrence_simple(gi, rt = rep(1.15, t_len), history = hist0)
  dow_true <- c(1.2, 1.15, 1.05, 1.0, 1.1, 0.75, 0.75)
  mu <- cr_convolve(inf, delay, history = hist0) *
    dow_true[((seq_len(t_len) - 1L) %% 7L) + 1L]
  obs <- stats::rnbinom(t_len, mu = mu, size = 15)

  for (prop_mode in c("rw_cov", "independent", "rw_diag")) {
    fit2 <- cr_smc2(
      observations = obs,
      gi = gi,
      delay = delay,
      n_particles = 48L,
      max_particles = 48L,
      n_param_particles = 16L,
      n_rejuvenate = 2L,
      ar_order = 1L,
      prior_lower = c(0.0, 0.005, 0.90, 4.0),
      prior_upper = c(0.0, 0.25, 1.0, 40.0),
      proposal = prop_mode,
      proposal_scale = 0.9,
      proposal_sd = c(0.05, 0.04, 0.02, 4.0),
      week_effect = prop_mode == "rw_cov",
      week_length = 7L,
      dow_prior_sd = 0.35,
      r0 = 1.15,
      history = hist0,
      nowcast_draws = 24L
    )
    expect_s3_class(fit2, "cr_smc2_fit")
    expect_true(is.finite(fit2$log_evidence))
    expect_identical(unique(fit2$theta_draws["sigma_global", ]), 0.0)
    expect_true(all(fit2$theta_draws["dispersion", ] >= 4.0))
    summ <- summary(fit2, probs = c(0.025, 0.5, 0.975))
    expect_s3_class(summ$theta, "data.frame")
    expect_true(all(c("q2.5", "q50", "q97.5") %in% colnames(summ$theta)))
    if (prop_mode == "rw_cov") {
      expect_identical(dim(fit2$dow_draws), c(7L, 16L))
      expect_equal(colSums(fit2$dow_draws), rep(7.0, 16L), tolerance = 1e-10)
      expect_s3_class(summ$dow, "data.frame")
      expect_gt(mean(fit2$dow_draws[1L, ]), mean(fit2$dow_draws[6:7, ]))
    }
    expect_output(print(fit2), "cr_smc2_fit")
  }

  # AR(2) hyperparameter inference
  fit_ar2 <- cr_smc2(
    observations = obs[1:18],
    gi = gi,
    delay = delay,
    n_particles = 32L,
    max_particles = 32L,
    n_param_particles = 12L,
    n_rejuvenate = 1L,
    ar_order = 2L,
    prior_lower = c(0.0, 0.01, 0.8, -0.4, 5.0),
    prior_upper = c(0.0, 0.15, 1.3, 0.1, 30.0),
    r0 = 1.15,
    history = hist0,
    nowcast_draws = 0L
  )
  expect_identical(nrow(fit_ar2$theta_draws), 5L)
  expect_identical(
    rownames(fit_ar2$theta_draws),
    c("sigma_global", "sigma_local", "phi1", "phi2", "dispersion")
  )
})

test_that("cr_smc2 expands inner particles on low acceptance", {
  skip_if_no_cr_lib()
  set.seed(404)

  gi <- c(0.3, 0.5, 0.2)
  delay <- c(0.5, 0.3, 0.2)
  t_len <- 18L
  hist0 <- c(25, 28, 30)
  inf <- cr_recurrence_simple(gi, rt = rep(1.2, t_len), history = hist0)
  obs <- stats::rnbinom(t_len, mu = cr_convolve(inf, delay), size = 14)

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
    prior_lower = c(0.01, 0.01, 0.90, 4.0),
    prior_upper = c(0.15, 0.20, 1.00, 30.0),
    r0 = 1.2,
    history = hist0,
    nowcast_draws = 20L
  )
  expect_s3_class(fit_exp, "cr_smc2_fit")
  expect_identical(fit_exp$initial_n_particles, 40L)
  expect_gte(fit_exp$n_expansions, 1L)
  expect_identical(fit_exp$n_particles, 80L)
  expect_identical(dim(fit_exp$rt_draws)[3L], 80L)
  expect_identical(dim(fit_exp$final_log_rt)[3L], 80L)
  expect_true(is.finite(fit_exp$log_evidence))
  expect_true(is.finite(fit_exp$outer_ess))

  # Sequential cr_update inherits the expanded particle count cleanly
  upd <- cr_update(fit_exp, obs[17:18])
  expect_identical(upd$n_particles, 80L)
  expect_identical(dim(upd$rt_draws)[3L], 80L)
})

test_that("cr_smc and cr_smc2 enforce strictly positive dispersion", {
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

  expect_error(
    cr_smc(
      observations = obs,
      gi = gi,
      delay = delay,
      n_particles = 100L,
      dispersion = 0.0,
      r0 = 1.2,
      history = hist0
    ),
    "dispersion"
  )

  expect_error(
    cr_smc2(
      observations = obs,
      gi = gi,
      delay = delay,
      n_particles = 40L,
      max_particles = 40L,
      n_param_particles = 12L,
      prior_lower = c(0.0, 0.01, 0.85, 0.0),
      prior_upper = c(0.1, 0.2, 1.0, 0.0)
    ),
    "dispersion"
  )
})

test_that("cr_smc2 supports triangle chains, week_effect, AR(3), and update", {
  skip_if_no_cr_lib()
  set.seed(606)

  gi <- c(0.3, 0.5, 0.2)
  pre_d <- c(0.4, 0.6)
  delay <- c(0.3, 0.45, 0.25)
  t_len <- 18L
  h0 <- c(22, 25, 28)
  inf <- cr_recurrence_simple(gi, rt = rep(1.25, t_len), history = h0)
  onsets <- cr_convolve(inf, pre_d, history = h0)
  full_exp <- cr_contributions(
    onsets,
    delay,
    stop = t_len + length(delay) - 1L,
    indexing = "primary"
  )
  full_obs <- array(
    stats::rnbinom(length(full_exp), mu = as.double(full_exp), size = 16),
    dim = dim(full_exp)
  )
  tri_obs <- cr_table_contributions(full_obs, stop = t_len)

  fit_tri2 <- cr_smc2(
    observations = tri_obs,
    gi = gi,
    delay = list(pre_d, delay),
    obs_type = "triangle",
    n_particles = 32L,
    max_particles = 32L,
    n_param_particles = 10L,
    n_rejuvenate = 1L,
    week_effect = TRUE,
    week_length = 7L,
    r0 = 1.25,
    history = h0,
    nowcast_draws = 16L
  )
  expect_s3_class(fit_tri2, "cr_smc2_fit")
  expect_identical(dim(fit_tri2$obs_tri), c(1L, length(delay), t_len))
  expect_equal(
    mean(fit_tri2$model_spec$dow_w),
    1.0,
    tolerance = 1e-10
  )

  # AR(3) hyperparameter inference keeps model_spec$phi stationary
  cases_obs <- colSums(full_obs[, seq_len(t_len), drop = FALSE])
  fit_ar3 <- cr_smc2(
    observations = cases_obs,
    gi = gi,
    delay = list(pre_d, delay),
    n_particles = 32L,
    max_particles = 32L,
    n_param_particles = 10L,
    n_rejuvenate = 1L,
    ar_order = 3L,
    prior_lower = c(
      dispersion = 4.0, phi1 = 0.6, phi2 = -0.3, phi3 = -0.2,
      sigma_local = 0.01, sigma_global = 0.0
    ),
    prior_upper = c(
      dispersion = 30.0, phi1 = 1.1, phi2 = 0.2, phi3 = 0.2,
      sigma_local = 0.15, sigma_global = 0.0
    ),
    week_effect = TRUE,
    week_length = 7L,
    r0 = 1.25,
    history = h0,
    nowcast_draws = 16L
  )
  expect_identical(nrow(fit_ar3$theta_draws), 6L)
  expect_true(.ar_is_stable(fit_ar3$model_spec$phi))
  expect_equal(
    mean(fit_ar3$model_spec$dow_w),
    1.0,
    tolerance = 1e-10
  )

  # Online cr_update() after cr_smc2(..., week_effect = TRUE)
  fit_upd <- cr_update(fit_ar3, cases_obs[17:18])
  expect_identical(fit_upd$n_times, t_len + 2L)
  expect_true(is.finite(fit_upd$log_lik))
})

test_that("cr_smc and cr_smc2 validate inputs and uncoupled unequal r0 seed", {
  skip_if_no_cr_lib()
  set.seed(707)

  gi <- c(0.3, 0.5, 0.2)
  delay <- c(0.5, 0.3, 0.2)
  obs2 <- rbind(rep(20, 12L), rep(15, 12L))
  fit_indep <- cr_smc(
    observations = obs2,
    gi = gi,
    delay = delay,
    n_particles = 60L,
    mixing = "independent",
    r0 = c(1.5, 0.85),
    nowcast_draws = 0L
  )
  expect_true(all(fit_indep$infections_draws > 0.0))

  obs1 <- rep(20, 12L)
  expect_error(
    cr_smc2(obs1, gi = gi, init_sd = -0.1),
    "init_sd"
  )
  expect_error(
    cr_smc2(obs1, gi = gi, nowcast_draws = -1L),
    "nowcast_draws"
  )
  expect_error(
    cr_smc2(obs1, gi = gi, proposal_scale = 0.0),
    "proposal_scale"
  )
  expect_error(
    cr_smc2(
      obs1,
      gi = gi,
      prior_lower = c(bad = 0.0, sigma_local = 0.01, phi = 0.85,
                      dispersion = 2.0)
    ),
    "prior_lower"
  )
  expect_error(
    cr_smc(matrix(numeric(0), nrow = 0L, ncol = 5L), gi = gi),
    "observations"
  )
  expect_error(
    cr_smc(matrix(numeric(0), nrow = 2L, ncol = 0L), gi = gi),
    "observations"
  )
})
