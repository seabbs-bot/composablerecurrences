#' Locate the bundled or configured `libcomposablerecurrences` shared library
#'
#' Searches for the shared library staged inside the installed package during
#' installation, falling back to `getOption("composablerecurrences.lib_path")`
#' and `Sys.getenv("COMPOSABLERECURRENCES_LIB")`.
#'
#' @return Character scalar giving the resolved path, or `""` when absent.
#' @family library
#' @export
#' @examples
#' cr_lib_path()
cr_lib_path <- function() {
  opt <- getOption("composablerecurrences.lib_path", default = "")
  if (is.character(opt) && length(opt) == 1L && nzchar(opt) &&
      file.exists(opt)) {
    return(normalizePath(opt, mustWork = TRUE))
  }

  env <- Sys.getenv("COMPOSABLERECURRENCES_LIB", unset = "")
  if (nzchar(env) && file.exists(env)) {
    return(normalizePath(env, mustWork = TRUE))
  }

  candidates <- c(
    file.path("crlib", "lib", "libcomposablerecurrences.dylib"),
    file.path("crlib", "lib", "libcomposablerecurrences.so"),
    file.path("crlib", "bin", "libcomposablerecurrences.dll"),
    file.path("crlib", "lib", "libcomposablerecurrences.dll")
  )
  for (rel in candidates) {
    pkg_path <- system.file(
      rel,
      package = "composablerecurrences",
      mustWork = FALSE
    )
    if (nzchar(pkg_path) && file.exists(pkg_path)) {
      return(normalizePath(pkg_path, mustWork = TRUE))
    }
  }
  return("")
}

#' Check whether the `libcomposablerecurrences` runtime is available
#'
#' Attempts to load `libcomposablerecurrences` if present and verifies the
#' compiled ABI version against the R package shim.
#'
#' @return Logical scalar (`TRUE` if loaded and ready, `FALSE` otherwise).
#' @family library
#' @export
#' @examples
#' cr_has_lib()
cr_has_lib <- function() {
  if (isTRUE(.Call(c_cr_is_loaded))) {
    return(TRUE)
  }
  path <- cr_lib_path()
  if (!nzchar(path)) {
    return(FALSE)
  }
  ok <- tryCatch(
    isTRUE(.Call(c_cr_load_lib, path)),
    error = function(e) FALSE
  )
  return(ok)
}

#' Query the loaded `libcomposablerecurrences` ABI version
#'
#' Ensures the shared library is loaded and returns its integer ABI version.
#'
#' @return Integer scalar giving the C ABI version.
#' @family library
#' @export
#' @examplesIf cr_has_lib()
#' cr_abi_version()
cr_abi_version <- function() {
  .ensure_cr_lib()
  return(.Call(c_cr_abi_version))
}

.ensure_cr_lib <- function() {
  if (isTRUE(.Call(c_cr_is_loaded))) {
    return(invisible(TRUE))
  }
  path <- cr_lib_path()
  if (!nzchar(path)) {
    cli::cli_abort(c(
      "Could not locate the {.val libcomposablerecurrences} shared library.",
      i = paste(
        "Reinstall {.pkg composablerecurrences} with network access or set",
        "{.envvar COMPOSABLERECURRENCES_LIB} to a local build."
      )
    ))
  }
  .Call(c_cr_load_lib, path)
  return(invisible(TRUE))
}

.as_strata_matrix <- function(x, name = "x") {
  if (is.matrix(x)) {
    checkmate::assert_numeric(
      x,
      any.missing = FALSE,
      finite = TRUE,
      .var.name = name
    )
    storage.mode(x) <- "double"
    return(list(mat = x, was_vector = FALSE))
  }
  checkmate::assert_numeric(
    x,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE,
    .var.name = name
  )
  mat <- matrix(as.double(x), nrow = 1L)
  return(list(mat = mat, was_vector = TRUE))
}

.encode_param <- function(x, n_strata, n_times_req, name = "param") {
  if (is.null(x)) {
    return(NULL)
  }
  checkmate::assert_numeric(
    x,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE,
    .var.name = name
  )
  if (is.matrix(x)) {
    if (nrow(x) != n_strata || ncol(x) < n_times_req) {
      cli::cli_abort(c(
        "Invalid dimensions for {.arg {name}}.",
        x = "Expected a {n_strata} x {n_times_req} (or wider) matrix."
      ))
    }
    storage.mode(x) <- "double"
    return(list(3L, 0.0, x))
  }
  if (length(x) == 1L) {
    return(list(0L, as.double(x), NULL))
  }
  if (n_strata > 1L && length(x) == n_strata) {
    return(list(1L, 0.0, as.double(x)))
  }
  if (length(x) >= n_times_req) {
    return(list(2L, 0.0, as.double(x)))
  }
  if (length(x) == n_strata) {
    return(list(1L, 0.0, as.double(x)))
  }
  return(cli::cli_abort(c(
    "Incompatible length for {.arg {name}} ({length(x)}).",
    i = paste(
      "Supply a scalar, a length-{n_strata} stratum vector,",
      "a length-{n_times_req} time vector, or a {n_strata} x {n_times_req}",
      "matrix."
    )
  )))
}

.encode_kernel <- function(
  kernel,
  n_strata,
  n_times_req = 0L,
  indexing = c("secondary", "primary"),
  name = "kernel"
) {
  indexing <- rlang::arg_match(indexing)
  if (inherits(kernel, "cr_kernel")) {
    return(kernel)
  }
  checkmate::assert_numeric(
    kernel,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE,
    .var.name = name
  )
  dims <- dim(kernel)
  if (is.null(dims)) {
    return(structure(
      list(0L, as.integer(length(kernel)), 0L, 0L, as.double(kernel)),
      class = "cr_kernel"
    ))
  }
  if (length(dims) == 2L) {
    if (n_times_req > 0L && dims[1L] == n_strata && dims[2L] >= n_times_req) {
      cli::cli_abort(c(
        "Ambiguous 2D {.arg {name}} shape ({dims[1L]} x {dims[2L]}).",
        i = paste(
          "Wrap {.arg {name}} in {.fn cr_kernel} with explicit",
          "{.arg per_stratum} or {.arg time_varying} flags."
        )
      ))
    }
    if (dims[1L] == n_strata) {
      storage.mode(kernel) <- "double"
      return(structure(
        list(0L, as.integer(dims[2L]), 0L, 1L, kernel),
        class = "cr_kernel"
      ))
    }
    kind <- if (indexing == "primary") 2L else 1L
    storage.mode(kernel) <- "double"
    return(structure(
      list(kind, as.integer(dims[1L]), as.integer(dims[2L]), 0L, kernel),
      class = "cr_kernel"
    ))
  }
  if (length(dims) == 3L) {
    if (dims[1L] != n_strata) {
      cli::cli_abort(
        "Leading dimension of 3D {.arg {name}} must equal {n_strata}."
      )
    }
    kind <- if (indexing == "primary") 2L else 1L
    storage.mode(kernel) <- "double"
    return(structure(
      list(kind, as.integer(dims[2L]), as.integer(dims[3L]), 1L, kernel),
      class = "cr_kernel"
    ))
  }
  return(cli::cli_abort(
    "{.arg {name}} must be a vector, matrix, or 3D array."
  ))
}

#' Specify a discrete lag kernel with explicit shape and time indexing
#'
#' Constructs an explicit kernel descriptor for [cr_recurrence()],
#' [cr_convolve()], [cr_contributions()], and [cr_step_particles()].
#'
#' @param weights Numeric vector (`L`), matrix (`S x L` when
#'   `per_stratum = TRUE`, or `L x T` when `time_varying = TRUE`), or 3D array
#'   (`S x L x T`).
#' @param time_varying Logical; whether the trailing dimension indexes discrete
#'   time.
#' @param per_stratum Logical; whether the leading dimension indexes strata.
#' @param indexing Character; `"secondary"` (indexed by output or report time)
#'   or `"primary"` (indexed by cohort or onset time) when
#'   `time_varying = TRUE`.
#'
#' @return An object of class `"cr_kernel"`.
#' @family recurrence
#' @family convolution
#' @export
#' @examples
#' cr_kernel(c(0.2, 0.5, 0.3))
cr_kernel <- function(
  weights,
  time_varying = FALSE,
  per_stratum = FALSE,
  indexing = c("secondary", "primary")
) {
  indexing <- rlang::arg_match(indexing)
  checkmate::assert_flag(time_varying)
  checkmate::assert_flag(per_stratum)
  checkmate::assert_numeric(
    weights,
    min.len = 1L,
    any.missing = FALSE,
    finite = TRUE
  )
  storage.mode(weights) <- "double"
  dims <- dim(weights)

  if (!time_varying && !per_stratum) {
    if (!is.null(dims)) {
      cli::cli_abort(
        "Fixed shared {.arg weights} must be a 1D numeric vector."
      )
    }
    return(structure(
      list(0L, as.integer(length(weights)), 0L, 0L, weights),
      class = "cr_kernel"
    ))
  }
  if (!time_varying && per_stratum) {
    checkmate::assert_matrix(weights)
    return(structure(
      list(0L, as.integer(ncol(weights)), 0L, 1L, weights),
      class = "cr_kernel"
    ))
  }
  kind <- if (indexing == "primary") 2L else 1L
  if (time_varying && !per_stratum) {
    checkmate::assert_matrix(weights)
    return(structure(
      list(kind, as.integer(nrow(weights)), as.integer(ncol(weights)), 0L,
           weights),
      class = "cr_kernel"
    ))
  }
  checkmate::assert_array(weights, d = 3L)
  return(structure(
    list(kind, as.integer(dims[2L]), as.integer(dims[3L]), 1L, weights),
    class = "cr_kernel"
  ))
}
