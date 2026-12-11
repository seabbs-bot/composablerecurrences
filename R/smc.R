#' Build a multi-strata contact or spatial mixing matrix
#'
#' Constructs a clean `S x S` mixing matrix for multi-location or age-stratified
#' real-time `R_t` estimation.
#'
#' @param n_strata Integer number of strata `S >= 1L`.
#' @param mixing Character mixing structure:
#'   - `"independent"`: identity matrix (`S x S`).
#'   - `"assortative"`: `(1 - epsilon) * I + epsilon / S` (or weighted by
#'     `weights` when supplied), keeping a share `1 - epsilon` within each
#'     stratum and distributing `epsilon` across strata.
#'   - `"custom"`: validates and normalises a user-supplied `matrix`.
#' @param epsilon Numeric mixing fraction in `[0, 1]` when
#'   `mixing = "assortative"` (`0.1` by default).
#' @param weights Optional positive length-`S` attraction weights (for example
#'   population sizes) used to distribute off-diagonal mixing when
#'   `mixing = "assortative"`.
#' @param matrix Numeric `S x S` contact matrix when `mixing = "custom"`.
#'
#' @return Numeric `S x S` matrix.
#' @family smc
#' @export
#' @examples
#' cr_mixing_matrix(3L, mixing = "assortative", epsilon = 0.15)
cr_mixing_matrix <- function(
  n_strata,
  mixing = c("independent", "assortative", "custom"),
  epsilon = 0.1,
  weights = NULL,
  matrix = NULL
) {
  mixing <- rlang::arg_match(mixing)
  checkmate::assert_int(n_strata, lower = 1L)
  S <- as.integer(n_strata)
  if (mixing == "independent") {
    return(diag(1.0, nrow = S, ncol = S))
  }
  if (mixing == "custom") {
    checkmate::assert_matrix(
      matrix,
      mode = "numeric",
      nrows = S,
      ncols = S,
      any.missing = FALSE
    )
    storage.mode(matrix) <- "double"
    return(matrix)
  }
  checkmate::assert_number(epsilon, lower = 0.0, upper = 1.0, finite = TRUE)
  if (is.null(weights)) {
    w_share <- rep(1.0 / S, S)
  } else {
    checkmate::assert_numeric(
      weights,
      len = S,
      lower = 1e-12,
      any.missing = FALSE,
      finite = TRUE
    )
    w_share <- as.double(weights) / sum(weights)
  }
  if (S == 1L) {
    return(matrix(1.0, nrow = 1L, ncol = 1L))
  }
  mat <- outer(w_share, rep(epsilon, S))
  diag(mat) <- (1.0 - epsilon) + epsilon * w_share
  return(mat)
}

#' Fit a real-time multi-strata renewal and reporting-triangle model via SMC
#'
#' Estimates latent time-varying reproduction numbers `R_{k,t}`, infections,
#' expected reports, and optional right-truncated reporting-triangle nowcasts
#' across `S` coupled strata using a C-level bootstrap particle filter backed
#' by `cr_recurrence_step_particles` and `cr_contributions`.
#'
#' @param observations Observed data:
#'   - Aggregated counts (`obs_type = "cases"`): numeric vector (`T`) for one
#'     stratum or `S x T` matrix (`NA` allowed for missing or forecast steps).
#'   - Right-truncated reporting triangle (`obs_type = "triangle"`): `L_d x T`
#'     matrix (1 stratum) or `S x L_d x T` 3D array indexed by primary onset
#'     time, with lag 0 in row 1 (`s + l > T` unreported cells may be `0` or
#'     `NA`).
#' @param gi Numeric generation-interval PMF (lag 1 first).
#' @param delay Numeric reporting-delay PMF (lag 0 first): vector of length
#'   `L_d` or `S x L_d` matrix.
#' @param obs_type Character; `"auto"` (detects 3D or `triangle` vs aggregated
#'   cases), `"cases"`, or `"triangle"`.
#' @param n_particles Integer number of particles `P >= 10L`.
#' @param mixing Character (`"independent"`, `"assortative"`, `"custom"`) or an
#'   `S x S` contact matrix.
#' @param epsilon Numeric mixing fraction in `[0, 1]` when
#'   `mixing = "assortative"`.
#' @param population Optional scalar or length-`S` susceptible population for
#'   hazard depletion (`NULL` for an undepleted renewal process).
#' @param sigma_global Non-negative SD of shared daily `log R_t` shocks across
#'   all strata.
#' @param sigma_local Non-negative SD of stratum-specific daily `log R_{k,t}`
#'   innovations.
#' @param phi Autoregressive persistence in `(0, 1]` on `log R_{k,t}` (`1.0`
#'   gives a random walk; `< 1` reverts towards `log(r0)`).
#' @param r0 Initial reproduction number (scalar or length-`S` vector).
#' @param init_sd Initial `log R_{k,0}` prior SD (`0.25` by default).
#' @param dispersion Observation overdispersion (`0` for Poisson, `> 0` for
#'   Negative Binomial size parameter `phi`; `10.0` Negative Binomial by
#'   default).
#' @param ascertainment Scalar or length-`S` reporting probability in `(0, 1]`.
#' @param history Optional pre-start infection seed (`S x H` matrix or vector).
#'   When `NULL`, an exponential seed is computed via [cr_growth()] from initial
#'   observations and `r0`.
#' @param imports Optional `S x T` matrix (or vector) of imported infections.
#' @param ess_threshold Resampling trigger as a fraction of `n_particles` in
#'   `(0, 1]` (`0.5` by default).
#' @param nowcast_draws Integer number of posterior predictive nowcast draws
#'   (`100L` by default; `0L` to skip nowcasting).
#'
#' @return An S3 object of class `"cr_smc_fit"` containing marginal
#'   `log_lik`, `ess`, posterior draws (`rt_draws`, `infections_draws`,
#'   `expected_reports_draws`, `nowcast_draws`), and terminal particle state
#'   for online updating via [cr_update()].
#' @family smc
#' @export
#' @examplesIf cr_has_lib()
#' set.seed(42)
#' gi <- c(0.2, 0.5, 0.3)
#' delay <- c(0.3, 0.5, 0.2)
#' inf <- cr_recurrence_simple(gi, rt = rep(1.25, 25), history = c(8, 9, 10))
#' obs <- rpois(25, cr_convolve(inf, delay))
#' fit <- cr_smc(obs, gi = gi, delay = delay, n_particles = 200L)
#' fit
cr_smc <- function(
  observations,
  gi,
  delay = 1.0,
  obs_type = c("auto", "cases", "triangle"),
  n_particles = 500L,
  mixing = "independent",
  epsilon = 0.1,
  population = NULL,
  sigma_global = 0.0,
  sigma_local = 0.08,
  phi = 1.0,
  r0 = 1.0,
  init_sd = 0.25,
  dispersion = 10.0,
  ascertainment = 1.0,
  history = NULL,
  imports = NULL,
  ess_threshold = 0.5,
  nowcast_draws = 100L
) {
  .ensure_cr_lib()
  prep <- .prepare_smc_inputs(
    observations = observations,
    gi = gi,
    delay = delay,
    obs_type = obs_type,
    n_particles = n_particles,
    mixing = mixing,
    epsilon = epsilon,
    population = population,
    r0 = r0,
    ascertainment = ascertainment,
    history = history,
    imports = imports,
    ess_threshold = ess_threshold,
    start_time = 1L,
    init_state = NULL,
    init_lrt = NULL,
    init_dtail = NULL
  )
  checkmate::assert_number(sigma_global, lower = 0.0, finite = TRUE)
  checkmate::assert_number(sigma_local, lower = 0.0, finite = TRUE)
  checkmate::assert_number(phi, lower = 0.0, upper = 1.0, finite = TRUE)
  checkmate::assert_number(init_sd, lower = 0.0, finite = TRUE)
  checkmate::assert_number(dispersion, lower = 0.0, finite = TRUE)
  checkmate::assert_int(nowcast_draws, lower = 0L)

  cfg <- c(
    prep$base_cfg,
    list(
      as.double(sigma_global),
      as.double(sigma_local),
      as.double(phi),
      as.double(dispersion),
      as.double(init_sd),
      as.integer(nowcast_draws)
    )
  )
  raw <- .Call(c_cr_smc_run, cfg)
  return(structure(
    c(
      raw,
      list(
        n_strata = prep$S,
        n_times = prep$T,
        n_particles = prep$P,
        obs_mode = prep$obs_mode,
        obs_cases = prep$obs_cases,
        obs_tri = prep$obs_tri,
        model_spec = list(
          gi = as.double(gi),
          delay_w = prep$delay_w,
          coupling = prep$coup_mat,
          population = population,
          sigma_global = as.double(sigma_global),
          sigma_local = as.double(sigma_local),
          phi = as.double(phi),
          r0 = prep$r0_vec,
          init_sd = as.double(init_sd),
          dispersion = as.double(dispersion),
          rho = prep$rho_vec,
          ess_threshold = as.double(ess_threshold),
          nowcast_draws = as.integer(nowcast_draws)
        )
      )
    ),
    class = "cr_smc_fit"
  ))
}

#' Fit static hyperparameters and latent trajectories via SMC2
#'
#' Runs sequential Monte Carlo squared (SMC2) in C over outer hyperparameter
#' particles `theta = (sigma_global, sigma_local, phi, dispersion)` with inner
#' particle-filter marginal likelihoods and particle marginal
#' Metropolis-Hastings rejuvenation moves.
#' Jointly infers global and local stratum `R_t` innovation SDs, persistence,
#' observation dispersion, latent `R_{k,t}`, and right-truncated
#' reporting-triangle nowcasts.
#'
#' @inheritParams cr_smc
#' @param n_particles Integer initial number of inner state particles `P` per
#'   parameter particle (`128L` by default).
#' @param max_particles Integer upper bound on inner state particles when
#'   adaptively expanding during PMMH rejuvenation (`4L * n_particles` by
#'   default). Set equal to `n_particles` to keep the inner ensemble fixed.
#' @param min_accept_rate Numeric minimum PMMH rejuvenation acceptance rate in
#'   `[0, 1]` before doubling the inner particle count up to `max_particles`
#'   following Chopin, Jacob, and Papaspiliopoulos (2013) (`0.2` by default).
#' @param n_param_particles Integer number of outer hyperparameter particles
#'   `M >= 4L` (`48L` by default).
#' @param n_rejuvenate Integer number of PMMH rejuvenation sweeps after outer
#'   resampling (`2L` by default).
#' @param prior_lower Named or length-4 numeric vector giving uniform prior
#'   lower bounds for `(sigma_global, sigma_local, phi, dispersion)`. Defaults to
#'   `c(0.0, 0.01, 0.85, 2.0)` for Negative Binomial observations; set the fourth
#'   entry of `prior_lower` and `prior_upper` to `0.0` for Poisson.
#' @param prior_upper Named or length-4 numeric vector giving uniform prior
#'   upper bounds for `(sigma_global, sigma_local, phi, dispersion)`. Defaults to
#'   `c(0.15, 0.25, 1.0, 50.0)`.
#' @param proposal_sd Optional length-4 numeric vector of random-walk MH
#'   proposal SDs (defaults to `0.18 * (prior_upper - prior_lower)`).
#'
#' @return An S3 object of class `c("cr_smc2_fit", "cr_smc_fit")` containing
#'   `theta_draws` (`4 x M` matrix with rownames), `log_evidence`,
#'   `outer_ess`, `accept_rate`, `initial_n_particles`, `n_expansions`, the
#'   expanded final `n_particles`, and smoothed latent state and nowcast draws.
#' @family smc
#' @export
#' @examplesIf cr_has_lib()
#' set.seed(99)
#' gi <- c(0.25, 0.5, 0.25)
#' delay <- c(0.4, 0.4, 0.2)
#' inf <- cr_recurrence_simple(gi, rt = rep(1.2, 20), history = c(10, 11, 12))
#' obs <- rpois(20, cr_convolve(inf, delay))
#' fit2 <- cr_smc2(
#'   obs,
#'   gi = gi,
#'   delay = delay,
#'   n_particles = 80L,
#'   n_param_particles = 20L,
#'   n_rejuvenate = 1L,
#'   prior_lower = c(0, 0.01, 0.99, 0),
#'   prior_upper = c(0, 0.25, 1.0, 0)
#' )
#' summary(fit2)
cr_smc2 <- function(
  observations,
  gi,
  delay = 1.0,
  obs_type = c("auto", "cases", "triangle"),
  n_particles = 128L,
  max_particles = 4L * n_particles,
  min_accept_rate = 0.2,
  n_param_particles = 48L,
  n_rejuvenate = 2L,
  prior_lower = c(0.0, 0.01, 0.85, 2.0),
  prior_upper = c(0.15, 0.25, 1.0, 50.0),
  proposal_sd = NULL,
  mixing = "independent",
  epsilon = 0.1,
  population = NULL,
  r0 = 1.0,
  init_sd = 0.25,
  ascertainment = 1.0,
  history = NULL,
  imports = NULL,
  ess_threshold = 0.5,
  nowcast_draws = 100L
) {
  .ensure_cr_lib()
  checkmate::assert_int(n_particles, lower = 10L)
  checkmate::assert_int(max_particles, lower = as.integer(n_particles))
  checkmate::assert_number(
    min_accept_rate,
    lower = 0.0,
    upper = 1.0,
    finite = TRUE
  )
  checkmate::assert_int(n_param_particles, lower = 4L)
  checkmate::assert_int(n_rejuvenate, lower = 0L)
  checkmate::assert_numeric(
    prior_lower,
    len = 4L,
    lower = 0.0,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_numeric(
    prior_upper,
    len = 4L,
    lower = 0.0,
    any.missing = FALSE,
    finite = TRUE
  )
  if (any(prior_lower > prior_upper)) {
    cli::cli_abort("{.arg prior_lower} must not exceed {.arg prior_upper}.")
  }
  if (prior_upper[3L] > 1.0) {
    cli::cli_abort("Upper bound for {.val phi} (entry 3) must not exceed 1.")
  }
  M <- as.integer(n_param_particles)
  lo <- as.double(prior_lower)
  hi <- as.double(prior_upper)
  if (is.null(proposal_sd)) {
    prop <- 0.18 * (hi - lo)
  } else {
    checkmate::assert_numeric(
      proposal_sd,
      len = 4L,
      lower = 0.0,
      any.missing = FALSE,
      finite = TRUE
    )
    prop <- as.double(proposal_sd)
  }

  th_init <- matrix(0.0, nrow = 4L, ncol = M)
  for (j in 1:4) {
    th_init[j, ] <- if (hi[j] > lo[j]) {
      stats::runif(M, min = lo[j], max = hi[j])
    } else {
      rep(lo[j], M)
    }
  }

  prep <- .prepare_smc_inputs(
    observations = observations,
    gi = gi,
    delay = delay,
    obs_type = obs_type,
    n_particles = n_particles,
    mixing = mixing,
    epsilon = epsilon,
    population = population,
    r0 = r0,
    ascertainment = ascertainment,
    history = history,
    imports = imports,
    ess_threshold = ess_threshold,
    start_time = 1L,
    init_state = NULL,
    init_lrt = NULL,
    init_dtail = NULL
  )
  checkmate::assert_number(init_sd, lower = 0.0, finite = TRUE)
  checkmate::assert_int(nowcast_draws, lower = 0L)

  cfg <- c(
    prep$base_cfg,
    list(
      M,
      as.integer(n_rejuvenate),
      th_init,
      lo,
      hi,
      prop,
      as.double(init_sd),
      as.integer(nowcast_draws),
      as.integer(max_particles),
      as.double(min_accept_rate)
    )
  )
  raw <- .Call(c_cr_smc2_run, cfg)
  rownames(raw$theta_draws) <- c(
    "sigma_global", "sigma_local", "phi", "dispersion"
  )
  th_means <- rowMeans(raw$theta_draws)

  return(structure(
    c(
      raw$pf,
      list(
        theta_draws = raw$theta_draws,
        theta_log_lik = raw$theta_log_lik,
        log_evidence = raw$log_evidence,
        outer_ess = raw$outer_ess,
        accept_rate = raw$accept_rate,
        initial_n_particles = prep$P,
        n_expansions = raw$n_expansions,
        n_strata = prep$S,
        n_times = prep$T,
        n_particles = raw$final_n_particles,
        n_param_particles = M,
        obs_mode = prep$obs_mode,
        obs_cases = prep$obs_cases,
        obs_tri = prep$obs_tri,
        model_spec = list(
          gi = as.double(gi),
          delay_w = prep$delay_w,
          coupling = prep$coup_mat,
          population = population,
          sigma_global = th_means[[1L]],
          sigma_local = th_means[[2L]],
          phi = th_means[[3L]],
          r0 = prep$r0_vec,
          init_sd = as.double(init_sd),
          dispersion = th_means[[4L]],
          rho = prep$rho_vec,
          ess_threshold = as.double(ess_threshold),
          nowcast_draws = as.integer(nowcast_draws)
        )
      )
    ),
    class = c("cr_smc2_fit", "cr_smc_fit")
  ))
}

#' Online real-time update of a fitted SMC or SMC2 model with new observations
#'
#' Advances the terminal particle ensemble (`final_state`, `final_log_rt`, and
#' `final_delay_tail`) forward across newly arrived aggregated case steps
#' without refitting earlier history.
#'
#' @param fit A `"cr_smc_fit"` or `"cr_smc2_fit"` object from [cr_smc()] or
#'   [cr_smc2()] fitted to aggregated case counts.
#' @param new_observations Numeric vector (`T_new` for `S = 1`, or `S` for a
#'   single new step across `S` strata when `n_strata > 1`) or `S x T_new`
#'   matrix of new case observations.
#' @param imports Optional `S x T_new` matrix (or vector) of new imported
#'   infections.
#'
#' @return An updated `"cr_smc_fit"` object covering the new window, with
#'   cumulative `log_lik` and updated terminal particle state.
#' @family smc
#' @export
#' @examplesIf cr_has_lib()
#' set.seed(7)
#' gi <- c(0.3, 0.5, 0.2)
#' inf <- cr_recurrence_simple(gi, rt = rep(1.2, 18), history = c(6, 7, 8))
#' obs <- rpois(18, inf)
#' fit1 <- cr_smc(obs[1:14], gi = gi, delay = 1.0, n_particles = 150L)
#' fit2 <- cr_update(fit1, obs[15:18])
#' fit2$n_times
cr_update <- function(fit, new_observations, imports = NULL) {
  .ensure_cr_lib()
  if (!inherits(fit, "cr_smc_fit")) {
    cli::cli_abort("{.arg fit} must inherit from {.cls cr_smc_fit}.")
  }
  if (fit$obs_mode != 0L) {
    cli::cli_abort(paste(
      "Incremental {.fn cr_update} requires aggregated case fits;",
      "refit with {.fn cr_smc} for updated reporting triangles."
    ))
  }
  S <- fit$n_strata
  ms <- fit$model_spec
  if (is.matrix(new_observations)) {
    checkmate::assert_matrix(
      new_observations,
      mode = "numeric",
      nrows = S,
      min.cols = 1L
    )
    storage.mode(new_observations) <- "double"
  } else {
    checkmate::assert_numeric(new_observations, min.len = 1L)
    if (S > 1L && length(new_observations) == S) {
      new_observations <- matrix(
        as.double(new_observations),
        nrow = S,
        ncol = 1L
      )
    } else if (S == 1L) {
      new_observations <- matrix(as.double(new_observations), nrow = 1L)
    } else {
      cli::cli_abort(paste(
        "Supply {.arg new_observations} as an {S} x T_new matrix",
        "for {S} strata."
      ))
    }
  }
  start_next <- fit$n_times + 1L
  imp_pad <- NULL
  if (!is.null(imports)) {
    imp_m <- .as_strata_matrix(imports, "imports")$mat
    if (nrow(imp_m) != S || ncol(imp_m) != ncol(new_observations)) {
      cli::cli_abort("{.arg imports} must match {.arg new_observations}.")
    }
    imp_pad <- cbind(
      matrix(0.0, nrow = S, ncol = fit$n_times),
      imp_m
    )
  }

  prep <- .prepare_smc_inputs(
    observations = new_observations,
    gi = ms$gi,
    delay = ms$delay_w,
    obs_type = "cases",
    n_particles = fit$n_particles,
    mixing = ms$coupling,
    epsilon = 0.0,
    population = ms$population,
    r0 = ms$r0,
    ascertainment = ms$rho,
    history = NULL,
    imports = imp_pad,
    ess_threshold = ms$ess_threshold,
    start_time = start_next,
    init_state = fit$final_state,
    init_lrt = fit$final_log_rt,
    init_dtail = fit$final_delay_tail
  )
  cfg <- c(
    prep$base_cfg,
    list(
      ms$sigma_global,
      ms$sigma_local,
      ms$phi,
      ms$dispersion,
      ms$init_sd,
      ms$nowcast_draws
    )
  )
  raw <- .Call(c_cr_smc_run, cfg)
  return(structure(
    list(
      log_lik = fit$log_lik + raw$log_lik,
      ess = c(fit$ess, raw$ess),
      rt_draws = .bind_time_3d(fit$rt_draws, raw$rt_draws),
      infections_draws = .bind_time_3d(
        fit$infections_draws, raw$infections_draws
      ),
      expected_reports_draws = .bind_time_3d(
        fit$expected_reports_draws, raw$expected_reports_draws
      ),
      nowcast_draws = if (!is.null(fit$nowcast_draws) &&
                          !is.null(raw$nowcast_draws)) {
        .bind_time_3d(fit$nowcast_draws, raw$nowcast_draws)
      } else {
        raw$nowcast_draws
      },
      final_state = raw$final_state,
      final_log_rt = raw$final_log_rt,
      final_delay_tail = raw$final_delay_tail,
      n_strata = S,
      n_times = fit$n_times + prep$T,
      n_particles = fit$n_particles,
      obs_mode = 0L,
      obs_cases = cbind(fit$obs_cases, prep$obs_cases),
      obs_tri = NULL,
      model_spec = ms
    ),
    class = "cr_smc_fit"
  ))
}

.bind_time_3d <- function(a, b) {
  da <- dim(a)
  db <- dim(b)
  out <- array(0.0, dim = c(da[1L], da[2L] + db[2L], da[3L]))
  out[, seq_len(da[2L]), ] <- a
  out[, da[2L] + seq_len(db[2L]), ] <- b
  return(out)
}

.parse_smc_observations <- function(observations, obs_type) {
  obs_type <- rlang::arg_match(obs_type, c("auto", "cases", "triangle"))
  d_obs <- dim(observations)
  if (obs_type == "auto") {
    obs_type <- if (!is.null(d_obs) && length(d_obs) == 3L) {
      "triangle"
    } else {
      "cases"
    }
  }
  if (obs_type == "cases") {
    if (!is.null(d_obs) && length(d_obs) != 2L) {
      cli::cli_abort(
        "Case {.arg observations} must be a numeric vector or 2D matrix."
      )
    }
    if (is.matrix(observations)) {
      checkmate::assert_numeric(observations, lower = 0.0, finite = TRUE)
      S <- nrow(observations)
      T_len <- ncol(observations)
      obs_cases <- matrix(as.double(observations), nrow = S, ncol = T_len)
    } else {
      checkmate::assert_numeric(
        observations,
        min.len = 1L,
        lower = 0.0,
        finite = TRUE
      )
      S <- 1L
      T_len <- length(observations)
      obs_cases <- matrix(as.double(observations), nrow = 1L, ncol = T_len)
    }
    return(list(
      obs_mode = 0L, S = S, T_len = T_len,
      obs_cases = obs_cases, obs_tri = NULL
    ))
  }
  checkmate::assert_numeric(observations, lower = 0.0, finite = TRUE)
  if (length(d_obs) == 2L) {
    S <- 1L
    obs_tri <- array(
      as.double(observations),
      dim = c(1L, d_obs[1L], d_obs[2L])
    )
    T_len <- d_obs[2L]
  } else if (length(d_obs) == 3L) {
    S <- d_obs[1L]
    T_len <- d_obs[3L]
    obs_tri <- array(as.double(observations), dim = d_obs)
  } else {
    cli::cli_abort(
      "Triangle {.arg observations} must be a 2D matrix or 3D array."
    )
  }
  return(list(
    obs_mode = 1L, S = S, T_len = T_len,
    obs_cases = NULL, obs_tri = obs_tri
  ))
}

.parse_smc_delay <- function(delay, S, obs_mode, obs_tri) {
  if (is.matrix(delay)) {
    checkmate::assert_numeric(
      delay,
      lower = 0.0,
      any.missing = FALSE,
      finite = TRUE
    )
    checkmate::assert_matrix(
      delay,
      mode = "numeric",
      nrows = S,
      any.missing = FALSE
    )
    delay_w <- matrix(as.double(delay), nrow = S, ncol = ncol(delay))
  } else {
    checkmate::assert_numeric(
      delay,
      min.len = 1L,
      lower = 0.0,
      any.missing = FALSE,
      finite = TRUE
    )
    delay_w <- matrix(
      rep(as.double(delay), each = S),
      nrow = S,
      ncol = length(delay)
    )
  }
  L_d <- ncol(delay_w)
  if (obs_mode == 1L && dim(obs_tri)[2L] != L_d) {
    cli::cli_abort(paste(
      "Triangle lag dimension ({dim(obs_tri)[2L]}) must match",
      "{.arg delay} length ({L_d})."
    ))
  }
  return(delay_w)
}

.prepare_smc_inputs <- function(
  observations,
  gi,
  delay,
  obs_type,
  n_particles,
  mixing,
  epsilon,
  population,
  r0,
  ascertainment,
  history,
  imports,
  ess_threshold,
  start_time,
  init_state,
  init_lrt,
  init_dtail
) {
  checkmate::assert_numeric(
    gi,
    min.len = 1L,
    lower = 0.0,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_int(n_particles, lower = 10L)
  checkmate::assert_number(ess_threshold, lower = 0.0, upper = 1.0)
  P <- as.integer(n_particles)

  parsed_obs <- .parse_smc_observations(observations, obs_type)
  obs_mode <- parsed_obs$obs_mode
  S <- parsed_obs$S
  T_len <- parsed_obs$T_len
  obs_cases <- parsed_obs$obs_cases
  obs_tri <- parsed_obs$obs_tri

  delay_w <- .parse_smc_delay(delay, S, obs_mode, obs_tri)
  L_d <- ncol(delay_w)

  if (is.matrix(mixing)) {
    coup_mat <- cr_mixing_matrix(S, mixing = "custom", matrix = mixing)
  } else {
    coup_mat <- cr_mixing_matrix(S, mixing = mixing, epsilon = epsilon)
  }
  c_enc <- .encode_coupling(coup_mat, S, start_time + T_len - 1L)
  k_enc <- .encode_kernel(as.double(gi), S)

  mods <- list()
  if (!is.null(population)) {
    mods <- list(cr_mod_depletion(population = population, form = "hazard"))
  }
  m_enc <- .encode_modifiers(mods, S, start_time + T_len - 1L)

  r0_vec <- .expand_stratum_vec(r0, S, "r0", upper = Inf)
  mu_log_r <- log(r0_vec)
  rho_vec <- .expand_stratum_vec(ascertainment, S, "ascertainment", upper = 1.0)

  hist_info <- .build_smc_seed(
    init_state, history, obs_mode, obs_cases, obs_tri, rho_vec, gi, L_d,
    r0_vec, coup_mat, S
  )
  hist_mat <- hist_info$hist_mat
  n_init_hist <- hist_info$n_init_hist
  n_delay_tail <- .resolve_delay_tail(init_dtail, obs_mode, L_d, n_init_hist)

  imp_mat <- NULL
  if (!is.null(imports)) {
    imp_in <- .as_strata_matrix(imports, "imports")$mat
    req_cols <- start_time + T_len - 1L
    if (nrow(imp_in) != S || ncol(imp_in) < req_cols) {
      cli::cli_abort(
        "{.arg imports} must be {S} x >= {req_cols}."
      )
    }
    imp_mat <- imp_in
  }

  base_cfg <- list(
    k_enc,
    c_enc,
    m_enc,
    as.integer(S),
    as.integer(T_len),
    P,
    as.integer(L_d),
    as.integer(start_time),
    as.integer(n_init_hist),
    as.integer(n_delay_tail),
    as.integer(obs_mode),
    obs_cases,
    obs_tri,
    delay_w,
    rho_vec,
    imp_mat,
    hist_mat,
    init_state,
    init_lrt,
    init_dtail,
    mu_log_r,
    as.double(ess_threshold)
  )
  return(list(
    base_cfg = base_cfg,
    S = as.integer(S),
    T = as.integer(T_len),
    P = P,
    obs_mode = obs_mode,
    obs_cases = obs_cases,
    obs_tri = obs_tri,
    delay_w = delay_w,
    coup_mat = coup_mat,
    r0_vec = r0_vec,
    rho_vec = rho_vec
  ))
}

.expand_stratum_vec <- function(x, S, name, upper = Inf) {
  checkmate::assert_numeric(
    x,
    lower = 1e-6,
    upper = upper,
    any.missing = FALSE,
    finite = TRUE,
    .var.name = name
  )
  vec <- if (length(x) == 1L) rep(as.double(x), S) else as.double(x)
  if (length(vec) != S) {
    cli::cli_abort("{.arg {name}} must have length 1 or {S}.")
  }
  return(vec)
}

.build_smc_seed <- function(
  init_state, history, obs_mode, obs_cases, obs_tri, rho_vec, gi, L_d, r0_vec,
  coup_mat, S
) {
  if (!is.null(init_state)) {
    return(list(hist_mat = NULL, n_init_hist = 0L))
  }
  if (is.null(history)) {
    init_tot <- .estimate_seed_scale(obs_mode, obs_cases, obs_tri, rho_vec)
    n_seed <- max(length(gi), L_d - 1L)
    gr <- cr_growth(
      gi = as.double(gi),
      r0 = r0_vec,
      coupling = coup_mat,
      initial_infections = init_tot,
      n_history = n_seed
    )
    hist_mat <- if (is.matrix(gr$history)) {
      gr$history
    } else {
      matrix(gr$history, nrow = 1L)
    }
  } else {
    hist_mat <- .prepare_history(history, S, "history")$data
  }
  return(list(hist_mat = hist_mat, n_init_hist = ncol(hist_mat)))
}

.resolve_delay_tail <- function(init_dtail, obs_mode, L_d, n_init_hist) {
  if (!is.null(init_dtail)) {
    return(dim(init_dtail)[2L])
  }
  if (obs_mode == 0L) {
    return(min(max(L_d - 1L, 0L), n_init_hist))
  }
  return(0L)
}

.estimate_seed_scale <- function(obs_mode, obs_cases, obs_tri, rho_vec) {
  if (obs_mode == 0L) {
    w <- seq_len(min(5L, ncol(obs_cases)))
    vals <- obs_cases[, w, drop = FALSE]
    m <- rowMeans(vals, na.rm = TRUE)
  } else {
    w <- seq_len(min(5L, dim(obs_tri)[3L]))
    sub_tri <- obs_tri[, , w, drop = FALSE]
    m <- apply(sub_tri, 1L, function(a) {
      return(mean(colSums(a, na.rm = TRUE), na.rm = TRUE))
    })
  }
  m[!is.finite(m) | m <= 0.0] <- 1.0
  return(max(sum(m / rho_vec), 1.0))
}

.quantile_colnames <- function(probs) {
  pcts <- formatC(probs * 100, format = "fg", digits = 4)
  pcts <- trimws(pcts)
  pcts <- sub("\\.0+$", "", pcts)
  return(paste0("q", pcts))
}

#' Print a concise diagnostic overview of an SMC or SMC2 fit
#'
#' @param x A `"cr_smc_fit"` or `"cr_smc2_fit"` object.
#' @param ... Additional unused arguments.
#'
#' @return `x`, invisibly.
#' @family smc
#' @export
print.cr_smc_fit <- function(x, ...) {
  kind <- if (inherits(x, "cr_smc2_fit")) "SMC2" else "SMC"
  obs_lbl <- if (x$obs_mode == 1L) "reporting triangle" else "aggregated cases"
  cat(
    sprintf(
      "<cr_%s_fit> %d strata x %d time steps (%s, %d particles)\n",
      tolower(kind), x$n_strata, x$n_times, obs_lbl, x$n_particles
    )
  )
  cat(
    sprintf(
      "  Marginal log-likelihood: %.2f | Min/median ESS: %.1f / %.1f\n",
      x$log_lik, min(x$ess), stats::median(x$ess)
    )
  )
  if (inherits(x, "cr_smc2_fit")) {
    cat(
      sprintf(
        paste0(
          "  Outer: %d (ESS %.1f, accept %.1f%%, ",
          "log-evidence %.2f, expansions %d)\n"
        ),
        x$n_param_particles,
        x$outer_ess,
        100 * x$accept_rate,
        x$log_evidence,
        x$n_expansions
      )
    )
  }
  return(invisible(x))
}

#' Summarise posterior hyperparameters and terminal trajectories
#'
#' @param object A `"cr_smc_fit"` or `"cr_smc2_fit"` object.
#' @param probs Numeric vector of posterior quantile probabilities.
#' @param ... Additional unused arguments.
#'
#' @return A named list with `log_lik`, `min_ess`, `theta` (`data.frame` for
#'   `cr_smc2_fit` fits or `NULL`), `rt_tail`, and `infections_tail`.
#' @family smc
#' @export
summary.cr_smc_fit <- function(
  object,
  probs = c(0.05, 0.5, 0.95),
  ...
) {
  rt_df <- as.data.frame(object, variable = "rt", probs = probs)
  inf_df <- as.data.frame(object, variable = "infections", probs = probs)
  theta_df <- NULL
  if (inherits(object, "cr_smc2_fit")) {
    raw_q <- apply(
      object$theta_draws,
      1L,
      stats::quantile,
      probs = probs,
      names = FALSE
    )
    qs <- if (length(probs) == 1L) {
      matrix(raw_q, ncol = 1L)
    } else {
      t(raw_q)
    }
    colnames(qs) <- .quantile_colnames(probs)
    theta_df <- data.frame(
      parameter = rownames(object$theta_draws),
      mean = rowMeans(object$theta_draws),
      sd = apply(object$theta_draws, 1L, stats::sd),
      qs,
      row.names = NULL,
      check.names = FALSE
    )
  }
  return(list(
    log_lik = object$log_lik,
    min_ess = min(object$ess),
    theta = theta_df,
    rt_tail = utils::tail(rt_df, object$n_strata * min(5L, object$n_times)),
    infections_tail = utils::tail(
      inf_df, object$n_strata * min(5L, object$n_times)
    )
  ))
}

#' Extract tidy posterior quantile trajectories from an SMC or SMC2 fit
#'
#' @param x A `"cr_smc_fit"` or `"cr_smc2_fit"` object.
#' @param row.names Unused; included for S3 generic compatibility.
#' @param optional Unused; included for S3 generic compatibility.
#' @param variable Character; `"rt"`, `"infections"`, `"expected_reports"`, or
#'   `"nowcast"`.
#' @param probs Numeric vector of quantile probabilities.
#' @param ... Additional unused arguments.
#'
#' @return A `data.frame` with columns `stratum`, `time`, `variable`, `mean`,
#'   and one column per requested quantile (`q5`, `q50`, `q95`, ...).
#' @family smc
#' @export
as.data.frame.cr_smc_fit <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  variable = c("rt", "infections", "expected_reports", "nowcast"),
  probs = c(0.05, 0.5, 0.95),
  ...
) {
  variable <- rlang::arg_match(variable)
  checkmate::assert_numeric(
    probs,
    min.len = 1L,
    lower = 0.0,
    upper = 1.0,
    any.missing = FALSE
  )
  arr <- switch(
    variable,
    rt = x$rt_draws,
    infections = x$infections_draws,
    expected_reports = x$expected_reports_draws,
    nowcast = x$nowcast_draws
  )
  if (is.null(arr)) {
    cli::cli_abort("No {.val {variable}} draws stored in this fit.")
  }
  d <- dim(arr)
  S <- d[1L]
  T_len <- d[2L]
  n_rows <- S * T_len
  mat2 <- matrix(arr, nrow = n_rows, ncol = d[3L])
  means <- rowMeans(mat2)
  raw_q <- apply(mat2, 1L, stats::quantile, probs = probs, names = FALSE)
  q_mat <- if (length(probs) == 1L) {
    matrix(raw_q, ncol = 1L)
  } else {
    t(raw_q)
  }
  colnames(q_mat) <- .quantile_colnames(probs)
  out <- data.frame(
    stratum = rep(seq_len(S), times = T_len),
    time = rep(seq_len(T_len), each = S),
    variable = rep(variable, n_rows),
    mean = means,
    q_mat,
    row.names = row.names,
    check.names = FALSE
  )
  return(out)
}
