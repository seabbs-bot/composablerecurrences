#' Sum a time series over consecutive or custom reporting windows
#'
#' Aggregates a 1D time series or `S x T` multi-strata matrix across inclusive
#' 1-based window intervals.
#'
#' @param x Numeric vector (`T`) or matrix (`S x T`).
#' @param ends Integer vector of 1-based inclusive window end times. When
#'   `starts = NULL`, windows partition consecutive intervals
#'   `1..ends[1]`, `(ends[1] + 1)..ends[2]`, and so on.
#' @param starts Optional integer vector of 1-based inclusive window start
#'   times matching `length(ends)` (allowing gaps or overlapping windows).
#'
#' @return Numeric vector (if `x` is a vector) or `S x length(ends)` matrix.
#' @family utilities
#' @export
#' @examplesIf cr_has_lib()
#' cr_window_sums(1:14, ends = c(7L, 14L))
cr_window_sums <- function(x, ends, starts = NULL) {
  .ensure_cr_lib()
  inp <- .as_strata_matrix(x, "x")
  S <- nrow(inp$mat)
  T_len <- ncol(inp$mat)
  checkmate::assert_integerish(ends, min.len = 1L, any.missing = FALSE)
  ends_i <- as.integer(ends)
  W <- length(ends_i)

  starts_i <- NULL
  if (!is.null(starts)) {
    checkmate::assert_integerish(starts, len = W, any.missing = FALSE)
    starts_i <- as.integer(starts)
  }

  out <- .Call(
    c_cr_window_sums,
    inp$mat,
    starts_i,
    ends_i,
    as.integer(W),
    as.integer(S),
    as.integer(T_len)
  )
  if (inp$was_vector) {
    return(as.double(out[1L, ]))
  }
  return(out)
}

#' Solve the Euler-Lotka growth rate, stratum profile, and exponential seed
#'
#' Computes the asymptotic exponential growth rate `rate`, the normalised
#' stationary stratum profile (`sum(profile) == 1`), and an optional
#' pre-observation exponential seed history of length `n_history` for a linear
#' or coupled multi-strata renewal equation.
#'
#' @param gi Numeric vector of generation-interval weights (lag 1 first).
#' @param r0 Reproduction number or stratum gain: scalar or numeric vector of
#'   length `n_strata`.
#' @param coupling Optional `S x S` numeric contact or mixing matrix (`NULL`
#'   for independent strata).
#' @param initial_infections Total infections at time 0 across all strata,
#'   apportioned across strata by `profile` when building `history`.
#' @param n_history Integer number of pre-start history steps (`0L` to omit
#'   `history`).
#'
#' @return Named list with `rate` (numeric scalar when `coupling` is supplied
#'   or `S == 1`, or numeric vector of length `S` when `coupling = NULL` and
#'   `length(r0) > 1`), `profile` (numeric vector of length `S` when `coupling`
#'   is supplied, `1` when `S == 1`, or `NULL` for uncoupled multi-strata), and
#'   `history` (`NULL`, length-`n_history` vector when `S == 1` and
#'   `coupling = NULL`, or `S x n_history` matrix).
#' @family utilities
#' @export
#' @examplesIf cr_has_lib()
#' cr_growth(c(0.2, 0.5, 0.3), r0 = 1.4, n_history = 3L)
cr_growth <- function(
  gi,
  r0 = 1.0,
  coupling = NULL,
  initial_infections = 1.0,
  n_history = 0L
) {
  .ensure_cr_lib()
  checkmate::assert_numeric(
    gi,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_numeric(
    r0,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  checkmate::assert_number(initial_infections, finite = TRUE)
  checkmate::assert_int(n_history, lower = 0L)

  was_1d <- is.null(coupling) && length(r0) == 1L
  if (!is.null(coupling)) {
    checkmate::assert_matrix(
      coupling,
      mode = "numeric",
      any.missing = FALSE
    )
    if (nrow(coupling) != ncol(coupling)) {
      cli::cli_abort("{.arg coupling} must be a square S x S matrix.")
    }
    S <- nrow(coupling)
    storage.mode(coupling) <- "double"
  } else {
    S <- length(r0)
  }

  if (length(r0) == 1L) {
    gain_vec <- rep(as.double(r0), S)
  } else if (length(r0) == S) {
    gain_vec <- as.double(r0)
  } else {
    cli::cli_abort(
      "{.arg r0} has length {length(r0)}, expected 1 or {S}."
    )
  }

  res <- .Call(
    c_cr_growth,
    as.double(gi),
    coupling,
    gain_vec,
    as.double(initial_infections),
    as.integer(n_history),
    as.integer(S)
  )
  if (was_1d && !is.null(res$history)) {
    res$history <- as.double(res$history[1L, ])
  }
  return(res)
}
