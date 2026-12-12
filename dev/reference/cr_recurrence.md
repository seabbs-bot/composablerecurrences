# Run a composable multi-strata recurrence pipeline with state resumption

Evaluates a general discrete-time recurrence over
`start .. start + n_times - 1` with fixed or time-varying kernels, dense
or sparse couplings (`dgCMatrix`), composable step modifiers, and
optional flat state resumption.

## Usage

``` r
cr_recurrence(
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
)
```

## Arguments

- kernel:

  Numeric lag-1-first vector/array or
  [`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md)
  object.

- gain:

  Optional multiplicative gain (`R_t`).

- add:

  Optional additive input (such as imported infections).

- history:

  Optional pre-start history vector or `S x H` matrix (must be `NULL`
  when resuming from `state`).

- state:

  Optional flat numeric state vector returned by an earlier call with
  `return_state = TRUE`.

- coupling:

  Optional coupling: `NULL` (identity), length-`S` diagonal vector,
  `S x S` dense matrix, `S x S x T` time-varying array, or
  `Matrix::dgCMatrix` sparse matrix.

- modifiers:

  Optional list of modifier objects (`cr_mod_*()`).

- start:

  Integer 1-based start time (`1L` by default).

- n_strata:

  Optional integer number of strata (inferred from inputs when omitted).

- n_times:

  Optional integer number of steps to advance (inferred from `gain` or
  `add` when omitted).

- return_state:

  Logical; return the flat terminal state vector for resuming future
  runs.

- return_pressure:

  Logical; return pre-gain coupled renewal pressure.

- return_trace:

  Logical; return modifier state traces (`trace_rows x T`).

## Value

Named list containing `values` (`S x T` matrix) plus `state`,
`pressure`, and `trace` when requested.

## See also

Other recurrence:
[`cr_flow()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_flow.md),
[`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md),
[`cr_mod_allocate()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_allocate.md),
[`cr_mod_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_depletion.md),
[`cr_mod_recent_exp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_recent_exp.md),
[`cr_mod_redistribute()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_redistribute.md),
[`cr_mod_scale_clamp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_scale_clamp.md),
[`cr_recurrence_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md)

## Examples

``` r
mod <- cr_mod_depletion(population = c(20000, 30000), form = "hazard")
K <- matrix(c(0.9, 0.1, 0.1, 0.9), nrow = 2)
rt <- matrix(1.4, nrow = 2, ncol = 15)
cr_recurrence(
  kernel = c(0.2, 0.5, 0.3),
  gain = rt,
  history = matrix(5, nrow = 2, ncol = 3),
  coupling = K,
  modifiers = list(mod),
  return_state = TRUE
)
#> $values
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]     [,7]     [,8]
#> [1,] 6.998775 7.555595 9.106070 10.76267 12.53608 14.82907 17.38798 20.42542
#> [2,] 6.999183 7.557044 9.109525 10.76960 12.54857 14.85036 17.42250 20.47969
#>          [,9]    [,10]    [,11]    [,12]    [,13]    [,14]    [,15]
#> [1,] 23.98914 28.13032 32.97944 38.62032 45.17740 52.78295 61.57487
#> [2,] 24.07236 28.25540 33.16453 38.89065 45.56789 53.34172 62.36774
#> 
#> $state
#> [1]    45.17740    52.78295    61.57487    45.56789    53.34172    62.36774
#> [7] 19617.14390 29614.60326
#> 
#> $pressure
#> NULL
#> 
#> $trace
#> NULL
#> 
```
