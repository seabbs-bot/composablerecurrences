# Lag-by-lag convolution contributions and expected reporting triangles

Computes each lag's individual contribution to a discrete delay
convolution, indexed either by secondary report time
(`indexing = "secondary"`) or by primary onset time
(`indexing = "primary"`, producing an expected reporting triangle
right-truncated at `stop`).

## Usage

``` r
cr_contributions(
  x,
  kernel,
  gain = NULL,
  history = NULL,
  start = 1L,
  stop = NULL,
  indexing = c("primary", "secondary")
)
```

## Arguments

- x:

  Numeric vector (`T_in`) or matrix (`S x T_in`) of primary events.

- kernel:

  Numeric delay weights (lag 0 first) or a
  [`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md)
  object.

- gain:

  Optional ascertainment or scale at report time (`NULL`, scalar,
  per-stratum vector, time vector, or `S x stop` matrix).

- history:

  Optional pre-start history vector or `S x H` matrix.

- start:

  Integer 1-based first kept time (`1L` by default).

- stop:

  Integer 1-based last report time (`ncol(x)` by default). Setting
  `stop = ncol(x)` with `indexing = "primary"` right-truncates
  unreported cells (`s + l > stop`) to zero;
  `stop = ncol(x) + n_lags - 1L` produces the untruncated expected
  reporting triangle.

- indexing:

  Character; `"primary"` (onset-by-delay reporting triangle) or
  `"secondary"` (report-time breakdown whose lag sum equals
  [`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md)).

## Value

If `x` is a vector, an `L x N_cols` matrix (`lags x times`). If `x` is a
matrix, an `S x L x N_cols` 3D array (`strata x lags x times`).

## See also

Other convolution:
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md),
[`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md),
[`cr_table_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_table_contributions.md)

## Examples

``` r
x <- c(10, 14, 18, 22, 25)
w <- c(0.3, 0.5, 0.2)
cr_contributions(x, w, stop = 5L, indexing = "primary")
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    3  4.2  5.4  6.6  7.5
#> [2,]    5  7.0  9.0 11.0  0.0
#> [3,]    2  2.8  3.6  0.0  0.0
```
