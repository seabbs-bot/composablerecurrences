#' Specify a multi-pool flow inside a depletion modifier
#'
#' Defines a flow between susceptible or compartment pools (`0L` denotes an
#' external source or sink outside the tracked pools) for [cr_mod_depletion()].
#'
#' @param from Integer source pool index (`0L` for births or inflow from
#'   outside, or `1..n_pools`).
#' @param to Integer destination pool index (`0L` for deaths or outflow, or
#'   `1..n_pools`, distinct from `from`).
#' @param demand Numeric scalar, per-stratum vector, time vector, or `S x T`
#'   matrix giving the flow demand or hazard rate.
#' @param form Character; `"hazard"`, `"share"`, or `"truncate"`.
#' @param kappa Non-negative smoothing parameter when `form = "truncate"`
#'   (`0` for an exact minimum).
#'
#' @return An object of class `"cr_flow"`.
#' @family recurrence
#' @export
#' @examples
#' cr_flow(from = 1L, to = 2L, demand = 0.02, form = "share")
cr_flow <- function(
  from,
  to,
  demand,
  form = c("hazard", "share", "truncate"),
  kappa = 0.0
) {
  form <- rlang::arg_match(form)
  checkmate::assert_int(from, lower = 0L)
  checkmate::assert_int(to, lower = 0L)
  if (as.integer(from) == as.integer(to)) {
    cli::cli_abort("{.arg from} and {.arg to} must refer to distinct pools.")
  }
  checkmate::assert_numeric(
    demand,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_number(kappa, lower = 0.0, finite = TRUE)
  form_id <- switch(form, hazard = 1L, truncate = 3L, share = 4L)
  return(structure(
    list(
      from = as.integer(from),
      to = as.integer(to),
      form = form_id,
      kappa = as.double(kappa),
      demand = demand
    ),
    class = "cr_flow"
  ))
}

#' Susceptible and multi-compartment depletion modifier
#'
#' Creates a depletion stage for [cr_recurrence()] and [cr_step_particles()],
#' supporting hazard, floor, or smooth-truncate draws, multi-pool vaccination
#' or waning flows, and optional overflow queueing.
#'
#' @param population Numeric scalar, per-stratum vector, time vector, or `S x T`
#'   matrix giving the scaling population size.
#' @param form Character draw form: `"hazard"`, `"floor"`, `"truncate"`, or
#'   `"none"` (flow-only compartment transition without drawing infections).
#' @param n_pools Integer number of tracked pools per stratum (`>= 1L`).
#' @param into_pool Integer `0L` (draw depletes pools) or `1..n_pools` (draw
#'   fills that pool).
#' @param queue_overflow Logical; when `form = "truncate"`, hold excess demand
#'   in a per-stratum queue across steps.
#' @param form_param Positive heterogeneity exponent `alpha` for `"hazard"` and
#'   `"floor"` (`1.0` for standard homogeneous mixing), or smoothing `kappa`
#'   (`>= 0`) for `"truncate"`.
#' @param weights Optional numeric vector of length `n_pools` giving relative
#'   susceptibility weights across pools.
#' @param init_pools Optional numeric vector (`n_pools` for 1 stratum) or
#'   `S x n_pools` matrix of initial pool counts.
#' @param flows Optional list of [cr_flow()] objects.
#'
#' @return An object of class `c("cr_mod_depletion", "cr_modifier")`.
#' @family recurrence
#' @export
#' @examples
#' cr_mod_depletion(population = c(50000, 80000), form = "hazard")
cr_mod_depletion <- function(
  population,
  form = c("hazard", "floor", "truncate", "none"),
  n_pools = 1L,
  into_pool = 0L,
  queue_overflow = FALSE,
  form_param = NULL,
  weights = NULL,
  init_pools = NULL,
  flows = list()
) {
  form <- rlang::arg_match(form)
  checkmate::assert_numeric(
    population,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_int(n_pools, lower = 1L)
  n_pools <- as.integer(n_pools)
  checkmate::assert_int(into_pool, lower = 0L, upper = n_pools)
  checkmate::assert_flag(queue_overflow)
  form_id <- switch(
    form,
    none = 0L,
    hazard = 1L,
    floor = 2L,
    truncate = 3L
  )
  if (is.null(form_param)) {
    form_param <- if (form %in% c("hazard", "floor")) 1.0 else 0.0
  }
  checkmate::assert_number(form_param, lower = 0.0, finite = TRUE)
  if (form %in% c("hazard", "floor") && form_param <= 0.0) {
    cli::cli_abort(
      "{.arg form_param} must be strictly positive for {.val {form}}."
    )
  }
  if (form %in% c("hazard", "floor") && form_param <= 0.0) {
    cli::cli_abort(
      "{.arg form_param} (alpha) must be strictly positive for {.val {form}}."
    )
  }
  if (!is.null(weights)) {
    checkmate::assert_numeric(
      weights,
      len = n_pools,
      lower = 0.0,
      any.missing = FALSE,
      finite = TRUE
    )
    weights <- as.double(weights)
  }
  checkmate::assert_list(flows, types = "cr_flow")

  return(structure(
    list(
      kind = 0L,
      population = population,
      n_pools = n_pools,
      draw_form = form_id,
      into_pool = as.integer(into_pool),
      queue_overflow = as.integer(queue_overflow),
      form_param = as.double(form_param),
      weights = weights,
      init_pools = init_pools,
      flows = flows
    ),
    class = c("cr_mod_depletion", "cr_modifier")
  ))
}

#' Spatial or inter-strata redistribution modifier
#'
#' Creates a spatial movement or post-draw redistribution stage using either a
#' column-stochastic movement matrix (`intensity = NULL`) or an off-diagonal
#' movement kernel scaled by a time- or stratum-varying `intensity`.
#'
#' @param matrix Numeric `S x S` movement matrix or kernel.
#' @param intensity Optional scalar, per-stratum vector, time vector, or `S x T`
#'   matrix of movement intensities (`NULL` for a direct matrix multiply).
#'
#' @return An object of class `c("cr_mod_redistribute", "cr_modifier")`.
#' @family recurrence
#' @export
#' @examples
#' m <- matrix(c(0.95, 0.05, 0.05, 0.95), nrow = 2)
#' cr_mod_redistribute(m)
cr_mod_redistribute <- function(matrix, intensity = NULL) {
  checkmate::assert_numeric(
    matrix,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_matrix(matrix, mode = "numeric", any.missing = FALSE)
  if (nrow(matrix) != ncol(matrix)) {
    cli::cli_abort("{.arg matrix} must be a square S x S matrix.")
  }
  storage.mode(matrix) <- "double"
  if (!is.null(intensity)) {
    checkmate::assert_numeric(
      intensity,
      min.len = 1L,
      any.missing = FALSE,
      finite = TRUE
    )
  }
  return(structure(
    list(kind = 1L, matrix = matrix, intensity = intensity),
    class = c("cr_mod_redistribute", "cr_modifier")
  ))
}

#' Grouped capacity or total allocation modifier
#'
#' Scales outputs within disjoint groups of strata so each group's sum matches
#' a target total.
#'
#' @param groups List of 1-based integer vectors partitioning or selecting
#'   strata into disjoint groups.
#' @param totals Numeric scalar, per-group vector, time vector, or
#'   `n_groups x T` matrix of target totals.
#'
#' @return An object of class `c("cr_mod_allocate", "cr_modifier")`.
#' @family recurrence
#' @export
#' @examples
#' cr_mod_allocate(list(c(1L, 2L), 3L), totals = c(100, 50))
cr_mod_allocate <- function(groups, totals) {
  checkmate::assert_list(groups, min.len = 1L)
  flat <- integer(0L)
  offsets <- integer(length(groups) + 1L)
  offsets[1L] <- 0L
  for (i in seq_along(groups)) {
    g <- groups[[i]]
    checkmate::assert_integerish(
      g,
      min.len = 1L,
      lower = 1L,
      any.missing = FALSE
    )
    gi <- as.integer(g) - 1L
    flat <- c(flat, gi)
    offsets[i + 1L] <- length(flat)
  }
  if (anyDuplicated(flat) > 0L) {
    cli::cli_abort("Strata indices in {.arg groups} must be disjoint.")
  }
  checkmate::assert_numeric(
    totals,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  return(structure(
    list(
      kind = 2L,
      n_groups = as.integer(length(groups)),
      offsets = as.integer(offsets),
      strata = as.integer(flat),
      totals = totals
    ),
    class = c("cr_mod_allocate", "cr_modifier")
  ))
}

#' Affine scale, shift, saturation, and clamping modifier
#'
#' Applies `clamp(scale * v + shift, lower, upper)` (or saturating Michaelis
#' cap `cap * (scale * v + shift) / (cap + scale * v + shift)` when `cap > 0`)
#' at each recurrence step.
#'
#' @param scale Numeric scale parameter (`1.0` by default).
#' @param shift Numeric additive shift parameter (`0.0` by default).
#' @param lower Numeric lower clamp bound (`-Inf` for unbounded).
#' @param upper Numeric upper clamp bound (`Inf` for unbounded).
#' @param cap Non-negative saturation cap (`0.0` for standard affine transform).
#'
#' @return An object of class `c("cr_mod_scale_clamp", "cr_modifier")`.
#' @family recurrence
#' @export
#' @examples
#' cr_mod_scale_clamp(scale = 0.9, lower = 0, upper = 500)
cr_mod_scale_clamp <- function(
  scale = 1.0,
  shift = 0.0,
  lower = -Inf,
  upper = Inf,
  cap = 0.0
) {
  checkmate::assert_numeric(
    scale,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_numeric(
    shift,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_number(lower)
  checkmate::assert_number(upper)
  if (lower > upper) {
    cli::cli_abort("{.arg lower} must not exceed {.arg upper}.")
  }
  checkmate::assert_number(cap, lower = 0.0, finite = TRUE)
  return(structure(
    list(
      kind = 3L,
      scale = scale,
      shift = shift,
      lower = as.double(lower),
      upper = as.double(upper),
      cap = as.double(cap)
    ),
    class = c("cr_mod_scale_clamp", "cr_modifier")
  ))
}

#' Recent-incidence exponential feedback modifier
#'
#' Multiplies step demand by `exp(coeff * sum_l weights[l] * y_{t - l})`,
#' modelling behavioural dampening or self-excitation from recent outputs.
#'
#' @param weights Numeric vector of lag weights (lag 1 first).
#' @param coeff Numeric feedback coefficient (negative for behavioural
#'   dampening).
#'
#' @return An object of class `c("cr_mod_recent_exp", "cr_modifier")`.
#' @family recurrence
#' @export
#' @examples
#' cr_mod_recent_exp(weights = c(0.5, 0.3, 0.2), coeff = -0.01)
cr_mod_recent_exp <- function(weights, coeff) {
  checkmate::assert_numeric(
    weights,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_numeric(
    coeff,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  return(structure(
    list(
      kind = 4L,
      weights = as.double(weights),
      coeff = coeff
    ),
    class = c("cr_mod_recent_exp", "cr_modifier")
  ))
}

.encode_sparse_coupling <- function(coupling, n_strata) {
  rlang::check_installed("Matrix", reason = "to use sparse Matrix couplings")
  coupling <- methods::as(
    methods::as(coupling, "generalMatrix"),
    "CsparseMatrix"
  )
  dims <- dim(coupling)
  if (dims[1L] != n_strata || dims[2L] != n_strata) {
    cli::cli_abort(
      "Sparse {.arg coupling} must have dimensions {n_strata} x {n_strata}."
    )
  }
  x_val <- as.double(coupling@x)
  p_val <- as.integer(coupling@p)
  i_val <- as.integer(coupling@i)
  return(list(4L, 0L, as.integer(length(x_val)), x_val, p_val, i_val))
}

.encode_coupling <- function(coupling, n_strata, n_times_req) {
  if (is.null(coupling)) {
    return(list(0L, 0L, 0L, NULL, NULL, NULL))
  }
  if (inherits(coupling, "sparseMatrix") || inherits(coupling, "Matrix")) {
    return(.encode_sparse_coupling(coupling, n_strata))
  }
  checkmate::assert_numeric(
    coupling,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  dims <- dim(coupling)
  if (is.null(dims)) {
    if (length(coupling) != n_strata) {
      cli::cli_abort(
        "Diagonal {.arg coupling} vector must have length {n_strata}."
      )
    }
    return(list(1L, 0L, 0L, as.double(coupling), NULL, NULL))
  }
  if (length(dims) == 2L) {
    if (dims[1L] != n_strata || dims[2L] != n_strata) {
      cli::cli_abort(
        "Dense {.arg coupling} must be {n_strata} x {n_strata}."
      )
    }
    storage.mode(coupling) <- "double"
    return(list(2L, 0L, 0L, coupling, NULL, NULL))
  }
  if (length(dims) == 3L) {
    if (dims[1L] != n_strata || dims[2L] != n_strata ||
        dims[3L] < n_times_req) {
      cli::cli_abort(paste(
        "Time-varying {.arg coupling} must be",
        "{n_strata} x {n_strata} x >= {n_times_req}."
      ))
    }
    storage.mode(coupling) <- "double"
    return(list(3L, as.integer(dims[3L]), 0L, coupling, NULL, NULL))
  }
  return(cli::cli_abort("Unsupported {.arg coupling} shape."))
}

.encode_modifiers <- function(modifiers, n_strata, n_times_req) {
  if (is.null(modifiers) || length(modifiers) == 0L) {
    return(list())
  }
  checkmate::assert_list(modifiers, types = "cr_modifier")
  out <- vector("list", length(modifiers))
  for (idx in seq_along(modifiers)) {
    m <- modifiers[[idx]]
    out[[idx]] <- .encode_one_modifier(m, n_strata, n_times_req)
  }
  return(out)
}

.encode_one_modifier <- function(m, n_strata, n_times_req) {
  if (m$kind == 0L) {
    p1 <- .encode_param(m$population, n_strata, n_times_req, "population")
    ip <- m$init_pools
    if (!is.null(ip)) {
      if (is.matrix(ip)) {
        if (nrow(ip) != n_strata || ncol(ip) != m$n_pools) {
          cli::cli_abort(
            "{.arg init_pools} must be a {n_strata} x {m$n_pools} matrix."
          )
        }
        storage.mode(ip) <- "double"
      } else if (n_strata == 1L && length(ip) == m$n_pools) {
        ip <- matrix(as.double(ip), nrow = 1L, ncol = m$n_pools)
      } else if (m$n_pools == 1L && length(ip) == n_strata) {
        ip <- matrix(as.double(ip), nrow = n_strata, ncol = 1L)
      } else {
        cli::cli_abort("Incompatible dimensions for {.arg init_pools}.")
      }
    }
    fl_enc <- lapply(m$flows, function(f) {
      return(list(
        f$from,
        f$to,
        f$form,
        f$kappa,
        .encode_param(f$demand, n_strata, n_times_req, "flow demand")
      ))
    })
    return(list(
      0L, m$n_pools, m$draw_form, m$into_pool, m$queue_overflow, 0L, 0L,
      m$form_param, p1, NULL, 0.0, 0.0, m$weights, ip, NULL, fl_enc,
      NULL, NULL
    ))
  }
  if (m$kind == 1L) {
    if (nrow(m$matrix) != n_strata) {
      cli::cli_abort(
        "Redistribute matrix has {nrow(m$matrix)} rows, expected {n_strata}."
      )
    }
    is_k <- as.integer(!is.null(m$intensity))
    p1 <- .encode_param(m$intensity, n_strata, n_times_req, "intensity")
    return(list(
      1L, 0L, 0L, 0L, 0L, 0L, is_k, 0.0, p1, NULL, 0.0, 0.0, NULL, NULL,
      m$matrix, list(), NULL, NULL
    ))
  }
  if (m$kind == 2L) {
    if (max(m$strata) >= n_strata) {
      cli::cli_abort(
        "Allocate group index exceeds number of strata ({n_strata})."
      )
    }
    p1 <- .encode_param(m$totals, m$n_groups, n_times_req, "totals")
    return(list(
      2L, 0L, 0L, 0L, 0L, m$n_groups, 0L, 0.0, p1, NULL, 0.0, 0.0, NULL,
      NULL, NULL, list(), m$offsets, m$strata
    ))
  }
  if (m$kind == 3L) {
    p1 <- .encode_param(m$scale, n_strata, n_times_req, "scale")
    p2 <- .encode_param(m$shift, n_strata, n_times_req, "shift")
    return(list(
      3L, 0L, 0L, 0L, 0L, 0L, 0L, m$cap, p1, p2, m$lower, m$upper, NULL,
      NULL, NULL, list(), NULL, NULL
    ))
  }
  p1 <- .encode_param(m$coeff, n_strata, n_times_req, "coeff")
  return(list(
    4L, 0L, 0L, 0L, 0L, as.integer(length(m$weights)), 0L, 0.0, p1, NULL,
    0.0, 0.0, m$weights, NULL, NULL, list(), NULL, NULL
  ))
}

#' Run a linear or coupled renewal recurrence without modifiers
#'
#' Evaluates a discrete-time renewal equation
#' `y_t = R_t * (C * sum_l g_l y_{t-l}) + add_t` across one or more strata.
#'
#' @param gi Numeric vector of generation-interval weights (lag 1 first).
#' @param rt Numeric vector (`T`, single stratum) or `S x T` matrix of
#'   reproduction numbers.
#' @param history Optional pre-start history vector (`H`) or `S x H` matrix
#'   (`NULL` for zeros).
#' @param coupling Optional `S x S` numeric contact matrix (`NULL` for
#'   identity).
#' @param add Optional imported infections matching the shape of `rt`.
#'
#' @return Numeric vector (if `rt` is a vector and `coupling = NULL`) or
#'   `S x T` matrix.
#' @family recurrence
#' @export
#' @examplesIf cr_has_lib()
#' cr_recurrence_simple(
#'   c(0.2, 0.5, 0.3),
#'   rt = rep(1.3, 20),
#'   history = c(5, 6, 8)
#' )
cr_recurrence_simple <- function(
  gi,
  rt,
  history = NULL,
  coupling = NULL,
  add = NULL
) {
  .ensure_cr_lib()
  checkmate::assert_numeric(
    gi,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  r_in <- .as_strata_matrix(rt, "rt")
  S <- nrow(r_in$mat)
  T_len <- ncol(r_in$mat)
  if (!is.null(coupling)) {
    checkmate::assert_matrix(coupling, mode = "numeric", any.missing = FALSE)
    if (nrow(coupling) != S || ncol(coupling) != S) {
      cli::cli_abort("{.arg coupling} must be an {S} x {S} matrix.")
    }
    storage.mode(coupling) <- "double"
  }
  add_mat <- NULL
  if (!is.null(add)) {
    a_in <- .as_strata_matrix(add, "add")
    if (nrow(a_in$mat) != S || ncol(a_in$mat) != T_len) {
      cli::cli_abort("{.arg add} must match dimensions of {.arg rt}.")
    }
    add_mat <- a_in$mat
  }
  h_in <- .prepare_history(history, S, "history")

  out <- .Call(
    c_cr_recurrence_simple,
    as.double(gi),
    coupling,
    r_in$mat,
    add_mat,
    h_in$data,
    h_in$n_hist,
    as.integer(S),
    as.integer(T_len)
  )
  if (r_in$was_vector && is.null(coupling)) {
    return(as.double(out[1L, ]))
  }
  return(out)
}

#' Run a susceptible-depletion renewal recurrence
#'
#' Evaluates a single-pool susceptible-depletion renewal equation and returns
#' both the incidence trajectory and the remaining susceptible pool per stratum.
#'
#' @inheritParams cr_recurrence_simple
#' @param population Numeric scalar (shared) or length-`S` vector of initial
#'   susceptible populations.
#' @param form Character depletion form: `"hazard"`, `"floor"`, or `"truncate"`.
#' @param form_param Positive heterogeneity exponent `alpha` (`1.0` by default
#'   for `"hazard"` and `"floor"`), or non-negative smoothing `kappa` for
#'   `"truncate"`.
#'
#' @return Named list with `values` (vector or `S x T` matrix) and
#'   `final_pool` (length-`S` numeric vector).
#' @family recurrence
#' @export
#' @examplesIf cr_has_lib()
#' cr_recurrence_depletion(
#'   gi = c(0.2, 0.5, 0.3),
#'   rt = rep(1.6, 30),
#'   population = 10000,
#'   history = c(5, 7, 10)
#' )
cr_recurrence_depletion <- function(
  gi,
  rt,
  population,
  history = NULL,
  coupling = NULL,
  add = NULL,
  form = c("hazard", "floor", "truncate"),
  form_param = NULL
) {
  .ensure_cr_lib()
  form <- rlang::arg_match(form)
  checkmate::assert_numeric(
    gi,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  r_in <- .as_strata_matrix(rt, "rt")
  S <- nrow(r_in$mat)
  T_len <- ncol(r_in$mat)
  checkmate::assert_numeric(
    population,
    lower = 1e-12,
    any.missing = FALSE,
    finite = TRUE
  )
  if (!(length(population) %in% c(1L, S))) {
    cli::cli_abort("{.arg population} must have length 1 or {S}.")
  }
  pop_ps <- length(population) == S && S > 1L
  if (!is.null(coupling)) {
    checkmate::assert_matrix(coupling, mode = "numeric", any.missing = FALSE)
    if (nrow(coupling) != S || ncol(coupling) != S) {
      cli::cli_abort("{.arg coupling} must be an {S} x {S} matrix.")
    }
    storage.mode(coupling) <- "double"
  }
  add_mat <- NULL
  if (!is.null(add)) {
    a_in <- .as_strata_matrix(add, "add")
    if (nrow(a_in$mat) != S || ncol(a_in$mat) != T_len) {
      cli::cli_abort("{.arg add} must match dimensions of {.arg rt}.")
    }
    add_mat <- a_in$mat
  }
  h_in <- .prepare_history(history, S, "history")
  form_id <- switch(form, hazard = 1L, floor = 2L, truncate = 3L)
  if (is.null(form_param)) {
    form_param <- if (form %in% c("hazard", "floor")) 1.0 else 0.0
  }
  checkmate::assert_number(form_param, lower = 0.0, finite = TRUE)
  if (form %in% c("hazard", "floor") && form_param <= 0.0) {
    cli::cli_abort(
      "{.arg form_param} must be strictly positive for {.val {form}}."
    )
  }

  res <- .Call(
    c_cr_recurrence_depletion,
    as.double(gi),
    coupling,
    as.double(population),
    pop_ps,
    form_id,
    as.double(form_param),
    r_in$mat,
    add_mat,
    h_in$data,
    h_in$n_hist,
    as.integer(S),
    as.integer(T_len)
  )
  if (r_in$was_vector && is.null(coupling) && length(population) == 1L) {
    res$values <- as.double(res$values[1L, ])
  }
  return(res)
}

#' Run a composable multi-strata recurrence pipeline with state resumption
#'
#' Evaluates a general discrete-time recurrence over
#' `start .. start + n_times - 1` with fixed or time-varying kernels, dense or
#' sparse couplings (`dgCMatrix`), composable step modifiers, and optional flat
#' state resumption.
#'
#' @param kernel Numeric lag-1-first vector/array or [cr_kernel()] object.
#' @param gain Optional multiplicative gain (`R_t`).
#' @param add Optional additive input (such as imported infections).
#' @param history Optional pre-start history vector or `S x H` matrix (must be
#'   `NULL` when resuming from `state`).
#' @param state Optional flat numeric state vector returned by an earlier call
#'   with `return_state = TRUE`.
#' @param coupling Optional coupling: `NULL` (identity), length-`S` diagonal
#'   vector, `S x S` dense matrix, `S x S x T` time-varying array, or
#'   `Matrix::dgCMatrix` sparse matrix.
#' @param modifiers Optional list of modifier objects (`cr_mod_*()`).
#' @param start Integer 1-based start time (`1L` by default).
#' @param n_strata Optional integer number of strata (inferred from inputs when
#'   omitted).
#' @param n_times Optional integer number of steps to advance (inferred from
#'   `gain` or `add` when omitted).
#' @param return_state Logical; return the flat terminal state vector for
#'   resuming future runs.
#' @param return_pressure Logical; return pre-gain coupled renewal pressure.
#' @param return_trace Logical; return modifier state traces (`trace_rows x T`).
#'
#' @return Named list containing `values` (`S x T` matrix) plus `state`,
#'   `pressure`, and `trace` when requested.
#' @family recurrence
#' @export
#' @examplesIf cr_has_lib()
#' mod <- cr_mod_depletion(population = c(20000, 30000), form = "hazard")
#' K <- matrix(c(0.9, 0.1, 0.1, 0.9), nrow = 2)
#' rt <- matrix(1.4, nrow = 2, ncol = 15)
#' cr_recurrence(
#'   kernel = c(0.2, 0.5, 0.3),
#'   gain = rt,
#'   history = matrix(5, nrow = 2, ncol = 3),
#'   coupling = K,
#'   modifiers = list(mod),
#'   return_state = TRUE
#' )
cr_recurrence <- function(
  kernel,
  gain = NULL,
  add = NULL,
  history = NULL,
  state = NULL,
  coupling = NULL,
  modifiers = list(),
  start = 1L,
  n_strata = NULL,
  n_times = NULL,
  return_state = FALSE,
  return_pressure = FALSE,
  return_trace = FALSE
) {
  .ensure_cr_lib()
  if (!is.null(history) && !is.null(state)) {
    cli::cli_abort("Supply at most one of {.arg history} or {.arg state}.")
  }
  checkmate::assert_int(start, lower = 1L)
  start <- as.integer(start)
  checkmate::assert_flag(return_state)
  checkmate::assert_flag(return_pressure)
  checkmate::assert_flag(return_trace)

  if (is.null(n_strata)) {
    n_strata <- .infer_strata(gain, add, history, coupling)
  }
  checkmate::assert_int(n_strata, lower = 1L)
  S <- as.integer(n_strata)

  if (is.null(n_times)) {
    n_times <- .infer_times(gain, add, start)
  }
  checkmate::assert_int(n_times, lower = 1L)
  T_len <- as.integer(n_times)
  stop_t <- start + T_len - 1L

  k_enc <- .encode_kernel(kernel, S, n_times_req = stop_t, name = "kernel")
  c_enc <- .encode_coupling(coupling, S, stop_t)
  m_enc <- .encode_modifiers(modifiers, S, stop_t)
  g_enc <- .encode_param(gain, S, stop_t, "gain")
  a_enc <- .encode_param(add, S, stop_t, "add")
  h_in <- .prepare_history(history, S, "history")

  sizes <- .Call(c_cr_recurrence_sizes, k_enc, m_enc, S)
  state_len <- sizes[1L]
  trace_rows <- sizes[2L]

  state_vec <- NULL
  if (!is.null(state)) {
    checkmate::assert_numeric(
      state,
      len = state_len,
      any.missing = FALSE,
      finite = TRUE
    )
    state_vec <- as.double(state)
  }

  res <- .Call(
    c_cr_recurrence_run,
    k_enc,
    c_enc,
    m_enc,
    g_enc,
    a_enc,
    h_in$data,
    h_in$n_hist,
    state_vec,
    start,
    S,
    T_len,
    if (return_state) state_len else 0L,
    return_pressure,
    if (return_trace) trace_rows else 0L
  )
  return(res)
}

#' Advance a batch of particles through a shared recurrence pipeline
#'
#' Steps `n_particles` trajectories over `start .. start + n_times - 1` in a
#' single C call, constructing the underlying recurrence operator once across
#' the entire particle ensemble.
#'
#' @inheritParams cr_recurrence
#' @param gain Optional gain (`R_t`), supporting shared parameters or
#'   per-particle shapes: length-`P` vector (when `particle_gain = TRUE`),
#'   `S x P` matrix (constant over `n_times` per particle when
#'   `particle_gain = TRUE`), or `S x n_times x P` 3D array.
#' @param add Optional additive input, supporting shared or per-particle shapes.
#' @param history Optional shared `S x H` history matrix or per-particle
#'   `S x H x P` 3D history array (when `state = NULL`).
#' @param state Optional `state_len x P` numeric matrix of particle states.
#' @param n_particles Integer number of particles `P` (inferred from `state`,
#'   `history`, or `gain` when omitted).
#' @param particle_gain Logical; interpret a vector (`P`), matrix (`S x P`), or
#'   3D array (`S x n_times x P`) `gain` as varying by particle.
#' @param particle_add Logical; interpret `add` as varying by particle.
#' @param return_state Logical; return the updated `state_len x P` state matrix
#'   (`TRUE` by default for sequential particle filtering).
#'
#' @return Named list with `values` (`S x n_times x P` array), `state`
#'   (`state_len x P` matrix when `return_state = TRUE`), and optional
#'   `pressure` and `trace` 3D arrays.
#' @family smc
#' @family recurrence
#' @export
#' @examplesIf cr_has_lib()
#' P <- 50L
#' rt_p <- matrix(runif(2 * P, 0.9, 1.5), nrow = 2, ncol = P)
#' h <- matrix(10, nrow = 2, ncol = 3)
#' step1 <- cr_step_particles(
#'   kernel = c(0.2, 0.5, 0.3),
#'   gain = rt_p,
#'   history = h,
#'   n_strata = 2L,
#'   n_times = 1L,
#'   n_particles = P,
#'   particle_gain = TRUE
#' )
#' dim(step1$state)
cr_step_particles <- function(
  kernel,
  gain = NULL,
  add = NULL,
  history = NULL,
  state = NULL,
  coupling = NULL,
  modifiers = list(),
  start = 1L,
  n_strata = NULL,
  n_times = 1L,
  n_particles = NULL,
  particle_gain = TRUE,
  particle_add = FALSE,
  return_state = TRUE,
  return_pressure = FALSE,
  return_trace = FALSE
) {
  .ensure_cr_lib()
  if (!is.null(history) && !is.null(state)) {
    cli::cli_abort("Supply at most one of {.arg history} or {.arg state}.")
  }
  checkmate::assert_int(start, lower = 1L)
  checkmate::assert_int(n_times, lower = 1L)
  checkmate::assert_flag(particle_gain)
  checkmate::assert_flag(particle_add)
  checkmate::assert_flag(return_state)
  checkmate::assert_flag(return_pressure)
  checkmate::assert_flag(return_trace)

  start <- as.integer(start)
  T_len <- as.integer(n_times)
  stop_t <- start + T_len - 1L

  if (is.null(n_strata)) {
    n_strata <- .infer_particle_strata(history, coupling, gain, particle_gain)
  }
  checkmate::assert_int(n_strata, lower = 1L)
  S <- as.integer(n_strata)

  if (is.null(n_particles)) {
    n_particles <- .infer_n_particles(state, history, gain, particle_gain)
  }
  checkmate::assert_int(n_particles, lower = 1L)
  P <- as.integer(n_particles)

  k_enc <- .encode_kernel(kernel, S, n_times_req = stop_t, name = "kernel")
  c_enc <- .encode_coupling(coupling, S, stop_t)
  m_enc <- .encode_modifiers(modifiers, S, stop_t)
  sizes <- .Call(c_cr_recurrence_sizes, k_enc, m_enc, S)
  state_len <- sizes[1L]
  trace_rows <- sizes[2L]

  g_enc <- if (particle_gain && !is.null(gain)) {
    .encode_particle_param(gain, S, T_len, P, "gain")
  } else {
    .encode_param(gain, S, stop_t, "gain")
  }
  a_enc <- if (particle_add && !is.null(add)) {
    .encode_particle_param(add, S, T_len, P, "add")
  } else {
    .encode_param(add, S, stop_t, "add")
  }

  hist_data <- NULL
  n_hist <- 0L
  hist_per_p <- FALSE
  if (!is.null(history)) {
    checkmate::assert_numeric(
      history,
      min.len = 1L,
      any.missing = FALSE,
      finite = TRUE
    )
    hd <- dim(history)
    if (length(hd) == 3L) {
      if (hd[1L] != S || hd[3L] != P) {
        cli::cli_abort("3D {.arg history} must have shape {S} x H x {P}.")
      }
      storage.mode(history) <- "double"
      hist_data <- history
      n_hist <- as.integer(hd[2L])
      hist_per_p <- TRUE
    } else {
      hp <- .prepare_history(history, S, "history")
      hist_data <- hp$data
      n_hist <- hp$n_hist
    }
  }

  state_mat <- NULL
  if (!is.null(state)) {
    checkmate::assert_matrix(
      state,
      mode = "numeric",
      nrows = state_len,
      ncols = P,
      any.missing = FALSE
    )
    storage.mode(state) <- "double"
    state_mat <- state
  }

  res <- .Call(
    c_cr_step_particles,
    k_enc,
    c_enc,
    m_enc,
    g_enc,
    a_enc,
    hist_data,
    n_hist,
    hist_per_p,
    state_mat,
    start,
    S,
    T_len,
    P,
    state_len,
    return_state,
    return_pressure,
    if (return_trace) trace_rows else 0L
  )
  return(res)
}

.encode_particle_param <- function(x, S, T_len, P, name) {
  checkmate::assert_numeric(
    x,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE,
    .var.name = name
  )
  d <- dim(x)
  if (is.null(d)) {
    if (length(x) == 1L) {
      return(list(0L, as.double(x), NULL))
    }
    if (length(x) == P) {
      return(list(4L, 0.0, as.double(x)))
    }
  } else if (length(d) == 2L && d[1L] == S && d[2L] == P) {
    storage.mode(x) <- "double"
    return(list(5L, 0.0, x))
  } else if (length(d) == 3L && d[1L] == S && d[2L] == T_len && d[3L] == P) {
    storage.mode(x) <- "double"
    return(list(6L, 0.0, x))
  }
  return(cli::cli_abort(paste(
    "Particle {.arg {name}} must have length {P}, shape {S} x {P},",
    "or shape {S} x {T_len} x {P}."
  )))
}

.infer_strata <- function(gain, add, history, coupling) {
  if (is.matrix(gain)) {
    return(nrow(gain))
  }
  if (is.matrix(add)) {
    return(nrow(add))
  }
  if (is.matrix(history)) {
    return(nrow(history))
  }
  if (!is.null(coupling)) {
    if (inherits(coupling, "Matrix") || !is.null(dim(coupling))) {
      return(dim(coupling)[1L])
    }
    return(length(coupling))
  }
  return(1L)
}

.infer_times <- function(gain, add, start) {
  if (is.matrix(gain)) {
    return(ncol(gain) - start + 1L)
  }
  if (is.matrix(add)) {
    return(ncol(add) - start + 1L)
  }
  if (!is.null(gain) && length(gain) > 1L) {
    return(length(gain) - start + 1L)
  }
  if (!is.null(add) && length(add) > 1L) {
    return(length(add) - start + 1L)
  }
  return(cli::cli_abort(
    "Cannot infer {.arg n_times}; supply {.arg n_times} explicitly."
  ))
}

.infer_particle_strata <- function(history, coupling, gain, particle_gain) {
  if (!is.null(history) && !is.null(dim(history))) {
    return(dim(history)[1L])
  }
  if (!is.null(coupling)) {
    if (inherits(coupling, "Matrix") || !is.null(dim(coupling))) {
      return(dim(coupling)[1L])
    }
    return(length(coupling))
  }
  if (particle_gain && !is.null(gain) && !is.null(dim(gain))) {
    return(dim(gain)[1L])
  }
  return(1L)
}

.infer_n_particles <- function(state, history, gain, particle_gain) {
  if (is.matrix(state)) {
    return(ncol(state))
  }
  if (!is.null(history) && length(dim(history)) == 3L) {
    return(dim(history)[3L])
  }
  if (particle_gain && !is.null(gain)) {
    d <- dim(gain)
    if (is.null(d) && length(gain) > 1L) {
      return(length(gain))
    }
    if (length(d) == 2L) {
      return(d[2L])
    }
    if (length(d) == 3L) {
      return(d[3L])
    }
  }
  return(cli::cli_abort(
    "Cannot infer {.arg n_particles}; supply {.arg n_particles} explicitly."
  ))
}
