# Discrete delay convolution and transposed adjoint convolution

Evaluates a forward discrete convolution (`transpose = FALSE`) or its
forward-reading transpose (`transpose = TRUE`) across one or more
strata.

## Usage

``` r
cr_convolve(
  x,
  kernel,
  gain = NULL,
  history = NULL,
  start = 1L,
  n_times = NULL,
  transpose = FALSE
)
```

## Arguments

- x:

  Numeric vector (`T_in`) or matrix (`S x T_in`, strata in rows and time
  in columns). Must cover at least `start + n_times - 1` time columns.

- kernel:

  Numeric delay weights (lag 0 first) or a
  [`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md)
  object.

- gain:

  Optional multiplicative scale (`NULL` for `1`, scalar, per-stratum
  vector, time vector, or `S x T_stop` matrix). Ignored when
  `transpose = TRUE`.

- history:

  Optional pre-start history (when `transpose = FALSE`) or post-stop
  tail (when `transpose = TRUE`), shaped as a vector or `S x H` matrix.

- start:

  Integer 1-based first output time (`1L` by default).

- n_times:

  Optional integer number of output time steps. Defaults to
  `ncol(x) - start + 1L`.

- transpose:

  Logical; if `TRUE`, evaluates the transposed forward-reading
  convolution.

## Value

Numeric vector (if `x` is a vector) or `S x n_times` matrix.

## See also

Other convolution:
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_contributions.md),
[`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md),
[`cr_table_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_table_contributions.md)

## Examples

``` r
cr_convolve(c(10, 12, 15, 20), kernel = c(0.2, 0.5, 0.3))
#> [1]  2.0  7.4 12.0 15.1
```
