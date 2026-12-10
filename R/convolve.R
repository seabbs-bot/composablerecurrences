#' Discrete delay convolution and transposed adjoint convolution
#'
#' Evaluates a forward discrete convolution (`transpose = FALSE`) or its
#' forward-reading transpose (`transpose = TRUE`) across one or more strata.
#'
#' @param x Numeric vector (`T_in`) or matrix (`S x T_in`, strata in rows and
#'   time in columns). Must cover at least `start + n_times - 1` time columns.
#' @param kernel Numeric delay weights (lag 0 first) or a [cr_kernel()]
#'   object.
#' @param gain Optional multiplicative scale (`NULL` for `1`, scalar,
#'   per-stratum vector, time vector, or `S x T_stop` matrix). Ignored when
#'   `transpose = TRUE`.
#' @param history Optional pre-start history (when `transpose = FALSE`) or
#'   post-stop tail (when `transpose = TRUE`), shaped as a vector or `S x H`
#'   matrix.
#' @param start Integer 1-based first output time (`1L` by default).
#' @param n_times Optional integer number of output time steps. Defaults to
#'   `ncol(x) - start + 1L`.
#' @param transpose Logical; if `TRUE`, evaluates the transposed forward-reading
#'   convolution.
#'
#' @return Numeric vector (if `x` is a vector) or `S x n_times` matrix.
#' @family convolution
#' @export
#' @examplesIf cr_has_lib()
#' cr_convolve(c(10, 12, 15, 20), kernel = c(0.2, 0.5, 0.3))
cr_convolve <- function(
  x,
  kernel,
  gain = NULL,
  history = NULL,
  start = 1L,
  n_times = NULL,
  transpose = FALSE
) {
  .ensure_cr_lib()
  inp <- .as_strata_matrix(x, "x")
  S <- nrow(inp$mat)
  t_in <- ncol(inp$mat)
  checkmate::assert_int(start, lower = 1L)
  start <- as.integer(start)
  if (is.null(n_times)) {
    n_times <- t_in - start + 1L
  }
  checkmate::assert_int(n_times, lower = 1L)
  n_times <- as.integer(n_times)
  stop_t <- start + n_times - 1L
  if (t_in < stop_t) {
    cli::cli_abort(
      "{.arg x} length ({t_in}) is less than {.val {stop_t}}."
    )
  }
  checkmate::assert_flag(transpose)

  k_enc <- .encode_kernel(kernel, S, n_times_req = stop_t, name = "kernel")
  g_enc <- if (transpose) {
    NULL
  } else {
    .encode_param(gain, S, stop_t, name = "gain")
  }
  h_mat <- .prepare_history(history, S, "history")

  out <- .Call(
    c_cr_convolve,
    inp$mat,
    k_enc,
    g_enc,
    h_mat$data,
    h_mat$n_hist,
    start,
    S,
    n_times,
    transpose
  )
  if (inp$was_vector) {
    return(as.double(out[1L, ]))
  }
  return(out)
}

#' Lag-by-lag convolution contributions and expected reporting triangles
#'
#' Computes each lag's individual contribution to a discrete delay convolution,
#' indexed either by secondary report time (`indexing = "secondary"`) or by
#' primary onset time (`indexing = "primary"`, producing an expected reporting
#' triangle right-truncated at `stop`).
#'
#' @param x Numeric vector (`T_in`) or matrix (`S x T_in`) of primary events.
#' @param kernel Numeric delay weights (lag 0 first) or a [cr_kernel()] object.
#' @param gain Optional ascertainment or scale at report time (`NULL`, scalar,
#'   per-stratum vector, time vector, or `S x stop` matrix).
#' @param history Optional pre-start history vector or `S x H` matrix.
#' @param start Integer 1-based first kept time (`1L` by default).
#' @param stop Integer 1-based last report time (`ncol(x)` by default). Setting
#'   `stop = ncol(x)` with `indexing = "primary"` right-truncates unreported
#'   cells (`s + l > stop`) to zero; `stop = ncol(x) + n_lags - 1L` produces
#'   the untruncated expected reporting triangle.
#' @param indexing Character; `"primary"` (onset-by-delay reporting triangle)
#'   or `"secondary"` (report-time breakdown whose lag sum equals
#'   [cr_convolve()]).
#'
#' @return If `x` is a vector, an `L x N_cols` matrix (`lags x times`). If `x`
#'   is a matrix, an `S x L x N_cols` 3D array (`strata x lags x times`).
#' @family convolution
#' @export
#' @examplesIf cr_has_lib()
#' x <- c(10, 14, 18, 22, 25)
#' w <- c(0.3, 0.5, 0.2)
#' cr_contributions(x, w, stop = 5L, indexing = "primary")
cr_contributions <- function(
  x,
  kernel,
  gain = NULL,
  history = NULL,
  start = 1L,
  stop = NULL,
  indexing = c("primary", "secondary")
) {
  .ensure_cr_lib()
  indexing <- rlang::arg_match(indexing)
  inp <- .as_strata_matrix(x, "x")
  S <- nrow(inp$mat)
  n_in <- ncol(inp$mat)
  checkmate::assert_int(start, lower = 1L)
  start <- as.integer(start)
  if (is.null(stop)) {
    stop <- n_in
  }
  checkmate::assert_int(stop, lower = start)
  stop <- as.integer(stop)
  is_pri <- identical(indexing, "primary")
  if (is_pri && n_in < start) {
    cli::cli_abort(
      "{.arg x} must have at least {.arg start} ({start}) time columns."
    )
  }

  k_enc <- .encode_kernel(
    kernel, S, n_times_req = stop, indexing = indexing, name = "kernel"
  )
  g_enc <- .encode_param(gain, S, stop, name = "gain")
  h_mat <- .prepare_history(history, S, "history")

  arr <- .Call(
    c_cr_contributions,
    inp$mat,
    n_in,
    k_enc,
    g_enc,
    h_mat$data,
    h_mat$n_hist,
    start,
    stop,
    S,
    is_pri
  )
  if (inp$was_vector) {
    dims <- dim(arr)
    return(matrix(arr, nrow = dims[2L], ncol = dims[3L]))
  }
  return(arr)
}

#' Right-truncate an observed reporting triangle by report time
#'
#' Zeroes cells of an observed reporting triangle (`lags x primary_times` or
#' `strata x lags x primary_times`, lag 0 first) whose report time exceeds
#' `stop` (`s + l > stop`).
#' The cut and output dimensions match
#' `cr_contributions(..., indexing = "primary", start = start, stop = stop)`.
#'
#' @param table Numeric matrix (`L x T_in`) or 3D array (`S x L x T_in`) of
#'   observed counts indexed by primary onset time, with lag 0 in row 1.
#' @param start Integer 1-based first primary time to keep (`1L` by default).
#' @param stop Integer 1-based last observed report time (`T_in` by default).
#'
#' @return Matrix (`L x N_cols`) or 3D array (`S x L x N_cols`) matching the
#'   rank of `table`.
#' @family convolution
#' @export
#' @examplesIf cr_has_lib()
#' tri <- matrix(1:12, nrow = 3, ncol = 4)
#' cr_table_contributions(tri, stop = 4L)
cr_table_contributions <- function(table, start = 1L, stop = NULL) {
  .ensure_cr_lib()
  checkmate::assert_numeric(
    table,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  dims <- dim(table)
  if (is.null(dims) || !(length(dims) %in% c(2L, 3L))) {
    cli::cli_abort("{.arg table} must be a 2D matrix or 3D array.")
  }
  was_2d <- length(dims) == 2L
  if (was_2d) {
    S <- 1L
    L <- dims[1L]
    n_in <- dims[2L]
    arr_in <- array(as.double(table), dim = c(1L, L, n_in))
  } else {
    S <- dims[1L]
    L <- dims[2L]
    n_in <- dims[3L]
    arr_in <- table
    storage.mode(arr_in) <- "double"
  }

  checkmate::assert_int(start, lower = 1L, upper = n_in)
  start <- as.integer(start)
  if (is.null(stop)) {
    stop <- n_in
  }
  checkmate::assert_int(stop, lower = start)
  stop <- as.integer(stop)

  out <- .Call(
    c_cr_table_contributions,
    arr_in,
    as.integer(L),
    as.integer(n_in),
    start,
    stop,
    as.integer(S)
  )
  if (was_2d) {
    od <- dim(out)
    return(matrix(out, nrow = od[2L], ncol = od[3L]))
  }
  return(out)
}

.prepare_history <- function(history, n_strata, name = "history") {
  if (is.null(history)) {
    return(list(data = NULL, n_hist = 0L))
  }
  if (is.matrix(history)) {
    checkmate::assert_numeric(
      history,
      any.missing = FALSE,
      finite = TRUE,
      .var.name = name
    )
    if (nrow(history) != n_strata) {
      cli::cli_abort(
        "{.arg {name}} has {nrow(history)} rows, expected {n_strata}."
      )
    }
    storage.mode(history) <- "double"
    return(list(data = history, n_hist = as.integer(ncol(history))))
  }
  checkmate::assert_numeric(
    history,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE,
    .var.name = name
  )
  if (n_strata != 1L) {
    cli::cli_abort(
      "Multi-strata calls ({n_strata} strata) need {.arg {name}} as a matrix."
    )
  }
  h_mat <- matrix(as.double(history), nrow = 1L)
  return(list(data = h_mat, n_hist = as.integer(ncol(h_mat))))
}
