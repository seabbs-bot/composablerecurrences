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

#' Compose a chain of discrete delay PMFs
#'
#' Convolves two or more discrete delay probability mass functions per stratum
#' into a single normalised delay distribution via `cr_compose_delays`.
#'
#' @param delays List of numeric vectors (length `L_k`) or `S x L_k` matrices
#'   representing consecutive delay stages.
#' @param n_strata Optional integer number of strata `S` (inferred from matrix
#'   rows or defaults to `1L`).
#'
#' @return Normalised numeric vector (when `n_strata == 1L` and all inputs are
#'   vectors) or `S x L_out` matrix.
#' @family convolution
#' @family smc
#' @export
#' @examplesIf cr_has_lib()
#' cr_compose_delays(list(c(0.4, 0.6), c(0.3, 0.5, 0.2)))
cr_compose_delays <- function(delays, n_strata = NULL) {
  .ensure_cr_lib()
  checkmate::assert_list(delays, min.len = 1L)
  any_mat <- any(vapply(delays, is.matrix, logical(1L)))
  if (is.null(n_strata)) {
    mat_idx <- which(vapply(delays, is.matrix, logical(1L)))
    S <- if (length(mat_idx) > 0L) nrow(delays[[mat_idx[[1L]]]]) else 1L
  } else {
    checkmate::assert_int(n_strata, lower = 1L)
    S <- as.integer(n_strata)
  }
  mats <- lapply(seq_along(delays), function(i) {
    d_i <- delays[[i]]
    if (is.matrix(d_i)) {
      checkmate::assert_matrix(
        d_i,
        mode = "numeric",
        nrows = S,
        min.cols = 1L,
        any.missing = FALSE
      )
      checkmate::assert_numeric(
        d_i,
        lower = 0.0,
        any.missing = FALSE,
        finite = TRUE
      )
      m <- matrix(as.double(d_i), nrow = S, ncol = ncol(d_i))
    } else {
      checkmate::assert_numeric(
        d_i,
        min.len = 1L,
        lower = 0.0,
        any.missing = FALSE,
        finite = TRUE
      )
      m <- matrix(rep(as.double(d_i), each = S), nrow = S, ncol = length(d_i))
    }
    return(m)
  })
  out <- .Call(c_cr_compose_delays, mats, as.integer(S))
  if (S == 1L && !any_mat && is.null(n_strata)) {
    return(as.double(out[1L, ]))
  }
  return(out)
}

#' Fit a real-time multi-strata renewal and reporting-triangle model via SMC
#'
#' Estimates latent time-varying reproduction numbers `R_{k,t}`, infections,
#' expected reports, and optional right-truncated nowcasts across `S` coupled
#' strata using a trimmed-Julia Negative Binomial bootstrap particle filter.
#'
#' @param observations Observed data:
#'   - Aggregated counts (`obs_type = "cases"`): numeric vector (`T`) for one
#'     stratum or `S x T` matrix (`NA` allowed for missing or forecast steps).
#'   - Right-truncated reporting triangle (`obs_type = "triangle"`): `L_d x T`
#'     matrix (1 stratum) or `S x L_d x T` 3D array indexed by primary onset
#'     time, with lag 0 in row 1 (`s + l > T` unreported cells may be `0` or
#'     `NA`).
#' @param gi Numeric generation-interval PMF (lag 1 first).
#' @param delay Numeric reporting-delay PMF (lag 0 first: vector `L_d` or
#'   `S x L_d` matrix), or a list of delay PMFs chaining multiple
#'   `EpiNow2`-style delay stages (`pre_delay` + reporting `delay` for reporting
#'   triangles, or composed into a single PMF for daily cases).
#' @param obs_type Character; `"auto"` (selects `"triangle"` for 3D reporting
#'   triangles vs `"cases"` for 1D/2D aggregated cases), `"cases"`, or
#'   `"triangle"`.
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
#' @param phi Numeric scalar or length-`p` AR(`p`) persistence coefficients on
#'   `log R_{k,t}` (`1.0` gives an AR(1) random walk; must satisfy Schur-Cohn
#'   stability).
#' @param r0 Initial reproduction number (scalar or length-`S` vector).
#' @param init_sd Initial `log R_{k,0}` prior SD (`0.25` by default).
#' @param dispersion Strictly positive Negative Binomial size parameter
#'   (`> 0`; `10.0` by default).
#' @param ascertainment Scalar or length-`S` reporting probability in `(0, 1]`.
#' @param truncation Optional numeric right-truncation delay PMF (lag 0 first)
#'   used for right-truncated nowcasting when `obs_type = "cases"`. Disallowed
#'   when `obs_type = "triangle"`.
#' @param dow_effect Optional positive day-of-week multiplier vector of length
#'   `W >= 2L` (normalised internally to mean `1.0`).
#' @param start_dow Integer 1-based day index in `1..W` for the first report
#'   step (`1L` by default).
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
#'   (`final_state`, `S x ar_order x P` `final_log_rt`, `final_delay_tail`) for
#'   online updating via [cr_update()].
#' @family smc
#' @export
#' @examplesIf cr_has_lib()
#' set.seed(42)
#' gi <- c(0.2, 0.5, 0.3)
#' delay <- c(0.3, 0.5, 0.2)
#' inf <- cr_recurrence_simple(gi, rt = rep(1.25, 25), history = c(8, 9, 10))
#' obs <- stats::rnbinom(25, mu = cr_convolve(inf, delay), size = 12)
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
  truncation = NULL,
  dow_effect = NULL,
  start_dow = 1L,
  history = NULL,
  imports = NULL,
  ess_threshold = 0.5,
  nowcast_draws = 100L
) {
  .ensure_cr_lib()
  checkmate::assert_number(sigma_global, lower = 0.0, finite = TRUE)
  checkmate::assert_number(sigma_local, lower = 0.0, finite = TRUE)
  checkmate::assert_numeric(
    phi,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  if (!.ar_is_stable(phi)) {
    cli::cli_abort("{.arg phi} violates AR(p) Schur-Cohn stationarity bounds.")
  }
  checkmate::assert_number(init_sd, lower = 0.0, finite = TRUE)
  checkmate::assert_number(dispersion, lower = 0.0, finite = TRUE)
  if (dispersion <= 0.0) {
    cli::cli_abort(
      "{.arg dispersion} must be strictly positive (Negative Binomial only)."
    )
  }
  checkmate::assert_int(nowcast_draws, lower = 0L)

  ar_order <- as.integer(length(phi))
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
    truncation = truncation,
    dow_effect = dow_effect,
    dow_len = if (is.null(dow_effect)) 0L else length(dow_effect),
    start_dow = start_dow,
    ar_order = ar_order,
    nowcast_draws = nowcast_draws,
    history = history,
    imports = imports,
    ess_threshold = ess_threshold,
    start_time = 1L,
    init_state = NULL,
    init_lrt = NULL,
    init_dtail = NULL
  )

  cfg <- c(
    prep$base_cfg,
    list(
      as.double(sigma_global),
      as.double(sigma_local),
      as.double(phi),
      as.double(dispersion),
      as.double(init_sd)
    )
  )
  raw <- .Call(c_cr_smc_run, cfg)
  next_dow <- if (prep$dow_len >= 2L) {
    ((prep$start_dow - 1L + prep$T) %% prep$dow_len) + 1L
  } else {
    1L
  }
  return(structure(
    c(
      raw,
      list(
        n_strata = prep$S,
        n_times = prep$T,
        n_particles = prep$P,
        ar_order = ar_order,
        obs_mode = prep$obs_mode,
        obs_cases = prep$obs_cases,
        obs_tri = prep$obs_tri,
        model_spec = list(
          gi = as.double(gi),
          pre_delay_w = prep$pre_delay_w,
          delay_w = prep$delay_w,
          delay_arg = if (is.null(prep$pre_delay_w)) {
            prep$delay_w
          } else {
            list(prep$pre_delay_w, prep$delay_w)
          },
          truncation = prep$trunc_w,
          dow_w = prep$dow_w,
          dow_len = prep$dow_len,
          start_dow = prep$start_dow,
          next_start_dow = next_dow,
          coupling = prep$coup_mat,
          population = population,
          sigma_global = as.double(sigma_global),
          sigma_local = as.double(sigma_local),
          phi = as.double(phi),
          ar_order = ar_order,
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
#' Runs sequential Monte Carlo squared (SMC2) in trimmed Julia over outer
#' hyperparameter particles `theta = (sigma_global, sigma_local, phi1..phip,
#' dispersion)` with inner particle-filter marginal likelihoods and particle
#' marginal Metropolis-Hastings rejuvenation moves.
#' Supports empirical weighted-covariance random-walk, Chopin independent
#' Gaussian, or diagonal random-walk MH proposals, blocked day-of-week effect
#' estimation, delay chains, AR(`p`) dynamics, and adaptive inner-particle
#' expansion.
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
#' @param ar_order Integer autoregressive order `p >= 1L` for `log R_{k,t}`
#'   (`1L` by default).
#' @param prior_lower Named or length-`3 + ar_order` numeric vector giving
#'   uniform prior lower bounds for `(sigma_global, sigma_local, phi1..phip,
#'   dispersion)`. Defaults to `c(0.0, 0.01, 0.85, 2.0)` when `ar_order == 1L`.
#'   The final entry (`dispersion`) must be strictly positive (`> 0`).
#' @param prior_upper Named or length-`3 + ar_order` numeric vector giving
#'   uniform prior upper bounds (`c(0.15, 0.25, 1.0, 50.0)` when
#'   `ar_order == 1L`).
#' @param proposal Character MH proposal kernel for core parameters: `"rw_cov"`
#'   (empirical weighted-covariance random walk, default), `"independent"`
#'   (Chopin independent Gaussian fit), or `"rw_diag"` (diagonal random walk).
#' @param proposal_scale Optional positive multiplier for the MH proposal
#'   scale (`NULL` uses theoretical defaults `2.38 / sqrt(d_free)` for
#'   `"rw_cov"` and `1.0` otherwise).
#' @param proposal_sd Optional length-`3 + ar_order` numeric vector of positive
#'   random-walk MH proposal SDs used by `"rw_diag"`.
#' @param week_effect Logical; estimate a zero-sum softmax day-of-week cycle of
#'   length `week_length` alongside `theta` (`FALSE` by default).
#' @param week_length Integer cycle length `W >= 2L` when `week_effect = TRUE`
#'   (`7L` by default).
#' @param dow_prior_sd Positive Normal prior SD on zero-sum day-of-week log
#'   effects when `week_effect = TRUE` (`0.35` by default).
#'
#' @return An S3 object of class `c("cr_smc2_fit", "cr_smc_fit")` containing
#'   `theta_draws` (`(3 + ar_order) x M`), optional `dow_draws` (`W x M`),
#'   `log_evidence`, `outer_ess`, `accept_rate`, `initial_n_particles`,
#'   `n_expansions`, the expanded final `n_particles`, and smoothed latent state
#'   and nowcast draws.
#' @family smc
#' @export
#' @examplesIf cr_has_lib()
#' set.seed(99)
#' gi <- c(0.25, 0.5, 0.25)
#' delay <- c(0.4, 0.4, 0.2)
#' inf <- cr_recurrence_simple(gi, rt = rep(1.2, 20), history = c(10, 11, 12))
#' obs <- stats::rnbinom(20, mu = cr_convolve(inf, delay), size = 12)
#' fit2 <- cr_smc2(
#'   obs,
#'   gi = gi,
#'   delay = delay,
#'   n_particles = 64L,
#'   n_param_particles = 16L,
#'   n_rejuvenate = 1L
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
  ar_order = 1L,
  prior_lower = NULL,
  prior_upper = NULL,
  proposal = c("rw_cov", "independent", "rw_diag"),
  proposal_scale = NULL,
  proposal_sd = NULL,
  mixing = "independent",
  epsilon = 0.1,
  population = NULL,
  r0 = 1.0,
  init_sd = 0.25,
  ascertainment = 1.0,
  truncation = NULL,
  dow_effect = NULL,
  week_effect = FALSE,
  week_length = 7L,
  start_dow = 1L,
  dow_prior_sd = 0.35,
  history = NULL,
  imports = NULL,
  ess_threshold = 0.5,
  nowcast_draws = 100L
) {
  .ensure_cr_lib()
  proposal <- rlang::arg_match(proposal)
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
  checkmate::assert_int(ar_order, lower = 1L)
  checkmate::assert_flag(week_effect)
  checkmate::assert_number(init_sd, lower = 0.0, finite = TRUE)
  checkmate::assert_int(nowcast_draws, lower = 0L)
  arp <- as.integer(ar_order)
  d_core <- 3L + arp
  p_info <- .validate_smc2_priors(
    prior_lower, prior_upper, arp, d_core, proposal_scale, proposal_sd
  )
  lo <- p_info$lo
  hi <- p_info$hi
  prop_scale <- p_info$prop_scale
  prop <- p_info$prop

  if (week_effect && !is.null(dow_effect)) {
    cli::cli_abort(
      "Supply either fixed {.arg dow_effect} or {.code week_effect = TRUE}."
    )
  }
  checkmate::assert_int(week_length, lower = 2L)
  checkmate::assert_number(dow_prior_sd, lower = 1e-6, finite = TRUE)

  M <- as.integer(n_param_particles)
  th_init <- .sample_smc2_theta_init(lo, hi, arp, M)

  dow_len_eff <- if (week_effect) {
    as.integer(week_length)
  } else if (!is.null(dow_effect)) {
    as.integer(length(dow_effect))
  } else {
    0L
  }
  dow_init <- if (week_effect) {
    matrix(
      stats::rnorm(
        (dow_len_eff - 1L) * M,
        mean = 0.0,
        sd = min(0.08, 0.25 * dow_prior_sd)
      ),
      nrow = dow_len_eff - 1L,
      ncol = M
    )
  } else {
    NULL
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
    truncation = truncation,
    dow_effect = dow_effect,
    dow_len = dow_len_eff,
    start_dow = start_dow,
    ar_order = arp,
    nowcast_draws = nowcast_draws,
    history = history,
    imports = imports,
    ess_threshold = ess_threshold,
    start_time = 1L,
    init_state = NULL,
    init_lrt = NULL,
    init_dtail = NULL
  )

  prop_code <- switch(
    proposal,
    rw_cov = 0L,
    independent = 1L,
    rw_diag = 2L
  )
  cfg <- c(
    prep$base_cfg,
    list(
      as.integer(max_particles),
      M,
      as.integer(n_rejuvenate),
      as.integer(prop_code),
      as.integer(week_effect),
      as.double(min_accept_rate),
      as.double(prop_scale),
      as.double(dow_prior_sd),
      lo,
      hi,
      prop,
      th_init,
      dow_init,
      as.double(init_sd)
    )
  )
  raw <- .Call(c_cr_smc2_run, cfg)
  phi_names <- if (arp == 1L) "phi" else paste0("phi", seq_len(arp))
  th_names <- c("sigma_global", "sigma_local", phi_names, "dispersion")
  rownames(raw$theta_draws) <- th_names
  if (!is.null(raw$dow_draws)) {
    rownames(raw$dow_draws) <- paste0("day", seq_len(dow_len_eff))
  }

  p_fin <- as.integer(raw$final_n_particles)
  nc_fin <- min(as.integer(nowcast_draws), p_fin)
  pf <- .slice_pf_particles(raw$pf, p_fin, nc_fin)

  th_fin <- rowMeans(raw$theta_draws)
  phi_fin <- th_fin[2L + seq_len(arp)]
  use_best <- any(th_fin < lo - 1e-12 | th_fin > hi + 1e-12) ||
    !.ar_is_stable(phi_fin)
  if (use_best) {
    m_best <- which.max(raw$theta_log_lik)
    th_fin <- as.double(raw$theta_draws[, m_best])
    dow_w_out <- if (week_effect && !is.null(raw$dow_draws)) {
      as.double(raw$dow_draws[, m_best])
    } else {
      prep$dow_w
    }
  } else {
    th_fin <- pmin(pmax(th_fin, lo), hi)
    dow_w_out <- if (week_effect && !is.null(raw$dow_draws)) {
      gm <- exp(rowMeans(log(raw$dow_draws)))
      as.double(gm * (length(gm) / sum(gm)))
    } else {
      prep$dow_w
    }
  }
  next_dow <- if (dow_len_eff >= 2L) {
    ((prep$start_dow - 1L + prep$T) %% dow_len_eff) + 1L
  } else {
    1L
  }

  return(structure(
    c(
      pf,
      list(
        theta_draws = raw$theta_draws,
        theta_log_lik = raw$theta_log_lik,
        dow_draws = raw$dow_draws,
        log_evidence = raw$log_evidence,
        outer_ess = raw$outer_ess,
        accept_rate = raw$accept_rate,
        initial_n_particles = prep$P,
        n_expansions = raw$n_expansions,
        n_strata = prep$S,
        n_times = prep$T,
        n_particles = p_fin,
        ar_order = arp,
        n_param_particles = M,
        proposal = proposal,
        obs_mode = prep$obs_mode,
        obs_cases = prep$obs_cases,
        obs_tri = prep$obs_tri,
        model_spec = list(
          gi = as.double(gi),
          pre_delay_w = prep$pre_delay_w,
          delay_w = prep$delay_w,
          delay_arg = if (is.null(prep$pre_delay_w)) {
            prep$delay_w
          } else {
            list(prep$pre_delay_w, prep$delay_w)
          },
          truncation = prep$trunc_w,
          dow_w = dow_w_out,
          dow_len = dow_len_eff,
          start_dow = prep$start_dow,
          next_start_dow = next_dow,
          coupling = prep$coup_mat,
          population = population,
          sigma_global = th_fin[[1L]],
          sigma_local = th_fin[[2L]],
          phi = as.double(th_fin[2L + seq_len(arp)]),
          ar_order = arp,
          r0 = prep$r0_vec,
          init_sd = as.double(init_sd),
          dispersion = th_fin[[d_core]],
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
#' @return An updated `"cr_smc_fit"` object covering the combined window, with
#'   cumulative `log_lik`, updated terminal particle state, and advanced
#'   day-of-week index.
#' @family smc
#' @export
#' @examplesIf cr_has_lib()
#' set.seed(7)
#' gi <- c(0.3, 0.5, 0.2)
#' inf <- cr_recurrence_simple(gi, rt = rep(1.2, 18), history = c(6, 7, 8))
#' obs <- stats::rnbinom(18, mu = inf, size = 12)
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

  cur_dow_len <- as.integer(ms$dow_len %||% 0L)
  cur_start_dow <- ms$next_start_dow %||% 1L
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
    truncation = ms$truncation,
    dow_effect = ms$dow_w,
    dow_len = cur_dow_len,
    start_dow = cur_start_dow,
    ar_order = ms$ar_order,
    nowcast_draws = ms$nowcast_draws,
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
      ms$init_sd
    )
  )
  raw <- .Call(c_cr_smc_run, cfg)
  ms_next <- ms
  if (cur_dow_len >= 2L) {
    ms_next$next_start_dow <- ((cur_start_dow - 1L + prep$T) %% cur_dow_len) +
      1L
  }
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
      ar_order = ms$ar_order,
      obs_mode = 0L,
      obs_cases = cbind(fit$obs_cases, prep$obs_cases),
      obs_tri = NULL,
      model_spec = ms_next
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

.slice_pf_particles <- function(pf, n_p, n_nc) {
  idx_p <- seq_len(n_p)
  pf$rt_draws <- pf$rt_draws[, , idx_p, drop = FALSE]
  pf$infections_draws <- pf$infections_draws[, , idx_p, drop = FALSE]
  pf$expected_reports_draws <-
    pf$expected_reports_draws[, , idx_p, drop = FALSE]
  if (!is.null(pf$nowcast_draws)) {
    pf$nowcast_draws <- pf$nowcast_draws[, , seq_len(n_nc), drop = FALSE]
  }
  if (!is.null(pf$final_state)) {
    pf$final_state <- pf$final_state[, idx_p, drop = FALSE]
  }
  pf$final_log_rt <- pf$final_log_rt[, , idx_p, drop = FALSE]
  if (!is.null(pf$final_delay_tail)) {
    pf$final_delay_tail <- pf$final_delay_tail[, , idx_p, drop = FALSE]
  }
  return(pf)
}

.align_theta_vec <- function(x, expected_names, arg_name) {
  checkmate::assert_numeric(
    x,
    len = length(expected_names),
    any.missing = FALSE,
    finite = TRUE,
    .var.name = arg_name
  )
  nms <- names(x)
  if (!is.null(nms) && any(nzchar(nms))) {
    if (!setequal(nms, expected_names)) {
      cli::cli_abort(paste(
        "Named {.arg {arg_name}} must contain names",
        "{.val {expected_names}}."
      ))
    }
    x <- x[expected_names]
  }
  return(as.double(x))
}

.validate_smc2_priors <- function(
  prior_lower, prior_upper, arp, d_core, proposal_scale, proposal_sd
) {
  phi_names <- if (arp == 1L) "phi" else paste0("phi", seq_len(arp))
  expected_names <- c("sigma_global", "sigma_local", phi_names, "dispersion")
  if (is.null(prior_lower)) {
    prior_lower <- if (arp == 1L) {
      c(0.0, 0.01, 0.85, 2.0)
    } else {
      c(0.0, 0.01, rep(-0.5, arp), 2.0)
    }
  }
  if (is.null(prior_upper)) {
    prior_upper <- if (arp == 1L) {
      c(0.15, 0.25, 1.0, 50.0)
    } else {
      c(0.15, 0.25, rep(1.2, arp), 50.0)
    }
  }
  lo <- .align_theta_vec(prior_lower, expected_names, "prior_lower")
  hi <- .align_theta_vec(prior_upper, expected_names, "prior_upper")
  if (lo[1L] < 0.0 || lo[2L] < 0.0) {
    cli::cli_abort("Lower bounds for {.val sigma} must be non-negative.")
  }
  if (lo[d_core] <= 0.0) {
    cli::cli_abort(
      "Lower bound for {.arg dispersion} must be strictly positive (> 0)."
    )
  }
  if (any(lo > hi)) {
    cli::cli_abort("{.arg prior_lower} must not exceed {.arg prior_upper}.")
  }
  if (arp == 1L && (abs(lo[3L]) > 1.0 || abs(hi[3L]) > 1.0)) {
    cli::cli_abort("Bounds for AR(1) {.val phi} must lie in [-1, 1].")
  }
  if (is.null(proposal_scale)) {
    prop_scale <- 0.0
  } else {
    checkmate::assert_number(proposal_scale, lower = 0.0, finite = TRUE)
    if (proposal_scale <= 0.0) {
      cli::cli_abort("{.arg proposal_scale} must be strictly positive.")
    }
    prop_scale <- as.double(proposal_scale)
  }
  prop <- NULL
  if (!is.null(proposal_sd)) {
    prop <- .align_theta_vec(proposal_sd, expected_names, "proposal_sd")
    if (any(prop[hi > lo] <= 0.0)) {
      cli::cli_abort(
        "{.arg proposal_sd} entries for free parameters must be > 0."
      )
    }
  }
  return(list(lo = lo, hi = hi, prop_scale = prop_scale, prop = prop))
}

.ar_is_stable <- function(phi) {
  p <- length(phi)
  if (p == 0L) {
    return(TRUE)
  }
  rho <- 1.0 - 1e-6
  if (p == 1L) {
    return(is.finite(phi[[1L]]) && abs(phi[[1L]] * rho) < 1.0)
  }
  if (!all(is.finite(phi))) {
    return(FALSE)
  }
  rp <- rho
  a <- numeric(p)
  b <- numeric(p)
  for (k in seq_len(p)) {
    a[k] <- -phi[[k]] * rp
    rp <- rp * rho
  }
  for (m in rev(seq_len(p))) {
    kappa <- a[m]
    if (abs(kappa) >= 1.0) {
      return(FALSE)
    }
    if (m == 1L) {
      break
    }
    denom <- 1.0 - kappa * kappa
    if (denom <= 0.0) {
      return(FALSE)
    }
    for (j in seq_len(m - 1L)) {
      b[j] <- (a[j] - kappa * a[m - j]) / denom
    }
    a[seq_len(m - 1L)] <- b[seq_len(m - 1L)]
  }
  return(TRUE)
}

.sample_smc2_theta_init <- function(lo, hi, arp, M) {
  d_core <- 3L + arp
  th <- matrix(0.0, nrow = d_core, ncol = M)
  ar_idx <- 2L + seq_len(arp)
  for (m in seq_len(M)) {
    for (j in seq_len(d_core)) {
      th[j, m] <- if (hi[j] > lo[j]) {
        stats::runif(1L, min = lo[j], max = hi[j])
      } else {
        lo[j]
      }
    }
    if (arp >= 2L && !.ar_is_stable(th[ar_idx, m])) {
      found <- FALSE
      for (attempt in seq_len(1000L)) {
        cand <- vapply(
          ar_idx,
          function(j) {
            if (hi[j] > lo[j]) {
              return(stats::runif(1L, lo[j], hi[j]))
            }
            return(lo[j])
          },
          numeric(1L)
        )
        if (.ar_is_stable(cand)) {
          th[ar_idx, m] <- cand
          found <- TRUE
          break
        }
      }
      if (!found) {
        zero_pt <- pmin(pmax(0.0, lo[ar_idx]), hi[ar_idx])
        if (.ar_is_stable(zero_pt)) {
          th[ar_idx, m] <- zero_pt
        } else {
          cli::cli_abort(
            "Could not find a stationary AR({arp}) point inside prior bounds."
          )
        }
      }
    }
  }
  return(th)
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
      checkmate::assert_matrix(
        observations,
        mode = "numeric",
        min.rows = 1L,
        min.cols = 1L
      )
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
    checkmate::assert_matrix(
      observations,
      mode = "numeric",
      min.rows = 1L,
      min.cols = 1L
    )
    S <- 1L
    obs_tri <- array(
      as.double(observations),
      dim = c(1L, d_obs[1L], d_obs[2L])
    )
    T_len <- d_obs[2L]
  } else if (length(d_obs) == 3L) {
    checkmate::assert_array(observations, mode = "numeric", d = 3L)
    if (any(d_obs < 1L)) {
      cli::cli_abort(
        "Triangle {.arg observations} dimensions must all be >= 1."
      )
    }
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

.as_delay_matrix <- function(x, S, name = "delay") {
  if (is.matrix(x)) {
    checkmate::assert_numeric(
      x,
      lower = 0.0,
      any.missing = FALSE,
      finite = TRUE,
      .var.name = name
    )
    checkmate::assert_matrix(
      x,
      mode = "numeric",
      nrows = S,
      min.cols = 1L,
      any.missing = FALSE,
      .var.name = name
    )
    return(matrix(as.double(x), nrow = S, ncol = ncol(x)))
  }
  checkmate::assert_numeric(
    x,
    min.len = 1L,
    lower = 0.0,
    any.missing = FALSE,
    finite = TRUE,
    .var.name = name
  )
  return(matrix(rep(as.double(x), each = S), nrow = S, ncol = length(x)))
}

.parse_smc_delay <- function(delay, S, obs_mode, obs_tri) {
  pre_delay_w <- NULL
  L_pre <- 0L
  if (is.list(delay)) {
    checkmate::assert_list(delay, min.len = 1L)
    k_stages <- length(delay)
    if (k_stages == 1L) {
      delay_w <- .as_delay_matrix(delay[[1L]], S, "delay[[1]]")
    } else if (obs_mode == 0L) {
      delay_w <- cr_compose_delays(delay, n_strata = S)
    } else {
      delay_w <- .as_delay_matrix(delay[[k_stages]], S, "delay[[last]]")
      pre_stages <- delay[seq_len(k_stages - 1L)]
      pre_delay_w <- cr_compose_delays(pre_stages, n_strata = S)
      L_pre <- as.integer(ncol(pre_delay_w))
    }
  } else {
    delay_w <- .as_delay_matrix(delay, S, "delay")
  }
  L_d <- as.integer(ncol(delay_w))
  if (obs_mode == 1L && dim(obs_tri)[2L] != L_d) {
    cli::cli_abort(paste(
      "Triangle lag dimension ({dim(obs_tri)[2L]}) must match",
      "reporting delay length ({L_d})."
    ))
  }
  L_eff <- if (L_pre > 0L) (L_pre + L_d - 1L) else L_d
  return(list(
    pre_delay_w = pre_delay_w,
    delay_w = delay_w,
    L_pre = L_pre,
    L_d = L_d,
    L_eff = L_eff
  ))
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
  truncation,
  dow_effect,
  dow_len,
  start_dow,
  ar_order,
  nowcast_draws,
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

  d_info <- .parse_smc_delay(delay, S, obs_mode, obs_tri)
  pre_delay_w <- d_info$pre_delay_w
  delay_w <- d_info$delay_w
  L_pre <- d_info$L_pre
  L_d <- d_info$L_d
  L_eff <- d_info$L_eff

  trunc_w <- NULL
  L_trunc <- 0L
  if (!is.null(truncation)) {
    if (obs_mode != 0L) {
      cli::cli_abort(
        "{.arg truncation} is only supported for {.code obs_type = \"cases\"}."
      )
    }
    checkmate::assert_numeric(
      truncation,
      min.len = 1L,
      lower = 0.0,
      any.missing = FALSE,
      finite = TRUE
    )
    if (sum(truncation) <= 0.0) {
      cli::cli_abort("{.arg truncation} must have positive sum.")
    }
    trunc_w <- as.double(truncation)
    L_trunc <- as.integer(length(trunc_w))
  }

  dow_w <- NULL
  if (!is.null(dow_effect)) {
    checkmate::assert_numeric(
      dow_effect,
      min.len = 2L,
      lower = 1e-9,
      any.missing = FALSE,
      finite = TRUE
    )
    dow_w <- as.double(dow_effect)
    dow_len <- as.integer(length(dow_w))
  }
  dow_len <- as.integer(dow_len)
  if (dow_len >= 2L) {
    checkmate::assert_int(start_dow, lower = 1L, upper = dow_len)
    start_dow_0 <- as.integer(start_dow - 1L)
  } else {
    checkmate::assert_int(start_dow, lower = 1L)
    start_dow_0 <- 0L
  }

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
    init_state, history, obs_mode, obs_cases, obs_tri, rho_vec, gi, L_eff,
    r0_vec, coup_mat, mixing, S
  )
  hist_mat <- hist_info$hist_mat
  n_init_hist <- hist_info$n_init_hist
  n_delay_tail <- .resolve_delay_tail(init_dtail, L_eff, n_init_hist)
  obs_tri_cfg <- obs_tri
  if (obs_mode == 1L && is.null(init_dtail) && n_delay_tail > 0L) {
    obs_tri_cfg <- array(NA_real_, dim = c(S, L_d, n_delay_tail + T_len))
    obs_tri_cfg[, , n_delay_tail + seq_len(T_len)] <- obs_tri
  }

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
    as.integer(L_pre),
    as.integer(L_d),
    as.integer(L_trunc),
    as.integer(start_time),
    as.integer(n_init_hist),
    as.integer(n_delay_tail),
    as.integer(obs_mode),
    as.integer(ar_order),
    as.integer(dow_len),
    as.integer(start_dow_0),
    as.integer(nowcast_draws),
    obs_cases,
    obs_tri_cfg,
    pre_delay_w,
    delay_w,
    trunc_w,
    dow_w,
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
    pre_delay_w = pre_delay_w,
    delay_w = delay_w,
    trunc_w = trunc_w,
    dow_w = dow_w,
    dow_len = dow_len,
    start_dow = as.integer(start_dow),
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
  init_state, history, obs_mode, obs_cases, obs_tri, rho_vec, gi, L_eff,
  r0_vec, coup_mat, mixing, S
) {
  if (!is.null(init_state)) {
    return(list(hist_mat = NULL, n_init_hist = 0L))
  }
  if (is.null(history)) {
    init_tot <- .estimate_seed_scale(obs_mode, obs_cases, obs_tri, rho_vec)
    n_seed <- max(length(gi), L_eff - 1L)
    seed_coup <- if (is.character(mixing) && mixing == "independent") {
      NULL
    } else {
      coup_mat
    }
    gr <- cr_growth(
      gi = as.double(gi),
      r0 = r0_vec,
      coupling = seed_coup,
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

.resolve_delay_tail <- function(init_dtail, L_eff, n_init_hist) {
  if (!is.null(init_dtail)) {
    return(dim(init_dtail)[2L])
  }
  return(min(max(L_eff - 1L, 0L), n_init_hist))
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

.summarise_draws_table <- function(draws_mat, label_vec, probs, col_name) {
  raw_q <- apply(draws_mat, 1L, stats::quantile, probs = probs, names = FALSE)
  qs <- if (length(probs) == 1L) matrix(raw_q, ncol = 1L) else t(raw_q)
  colnames(qs) <- .quantile_colnames(probs)
  df <- data.frame(
    name = label_vec,
    mean = rowMeans(draws_mat),
    sd = apply(draws_mat, 1L, stats::sd),
    qs,
    row.names = NULL,
    check.names = FALSE
  )
  names(df)[1L] <- col_name
  return(df)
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
#'   `cr_smc2_fit` fits or `NULL`), `dow` (`data.frame` when `week_effect =
#'   TRUE`, otherwise `NULL`), `rt_tail`, and `infections_tail`.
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
  dow_df <- NULL
  if (inherits(object, "cr_smc2_fit")) {
    theta_df <- .summarise_draws_table(
      object$theta_draws,
      rownames(object$theta_draws),
      probs,
      "parameter"
    )
    if (!is.null(object$dow_draws)) {
      dow_df <- .summarise_draws_table(
        object$dow_draws,
        rownames(object$dow_draws),
        probs,
        "day"
      )
    }
  }
  return(list(
    log_lik = object$log_lik,
    min_ess = min(object$ess),
    theta = theta_df,
    dow = dow_df,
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
