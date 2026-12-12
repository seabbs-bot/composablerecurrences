# Advance a batch of particles through a shared recurrence pipeline

Steps `n_particles` trajectories over `start .. start + n_times - 1` in
a single C call, constructing the underlying recurrence operator once
across the entire particle ensemble.

## Usage

``` r
cr_step_particles(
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
)
```

## Arguments

- kernel:

  Numeric lag-1-first vector/array or
  [`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md)
  object.

- gain:

  Optional gain (`R_t`), supporting shared parameters or per-particle
  shapes: length-`P` vector (when `particle_gain = TRUE`), `S x P`
  matrix (constant over `n_times` per particle when
  `particle_gain = TRUE`), or `S x n_times x P` 3D array.

- add:

  Optional additive input, supporting shared or per-particle shapes.

- history:

  Optional shared `S x H` history matrix or per-particle `S x H x P` 3D
  history array (when `state = NULL`).

- state:

  Optional `state_len x P` numeric matrix of particle states.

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

- n_particles:

  Integer number of particles `P` (inferred from `state`, `history`, or
  `gain` when omitted).

- particle_gain:

  Logical; interpret a vector (`P`), matrix (`S x P`), or 3D array
  (`S x n_times x P`) `gain` as varying by particle.

- particle_add:

  Logical; interpret `add` as varying by particle.

- return_state:

  Logical; return the updated `state_len x P` state matrix (`TRUE` by
  default for sequential particle filtering).

- return_pressure:

  Logical; return pre-gain coupled renewal pressure.

- return_trace:

  Logical; return modifier state traces (`trace_rows x T`).

## Value

Named list with `values` (`S x n_times x P` array), `state`
(`state_len x P` matrix when `return_state = TRUE`), and optional
`pressure` and `trace` 3D arrays.

## See also

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/as.data.frame.cr_smc_fit.md),
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_mixing_matrix()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mixing_matrix.md),
[`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md),
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md),
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/summary.cr_smc_fit.md)

Other recurrence:
[`cr_flow()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_flow.md),
[`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md),
[`cr_mod_allocate()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_allocate.md),
[`cr_mod_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_depletion.md),
[`cr_mod_recent_exp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_recent_exp.md),
[`cr_mod_redistribute()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_redistribute.md),
[`cr_mod_scale_clamp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_scale_clamp.md),
[`cr_recurrence()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence.md),
[`cr_recurrence_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_simple.md)

## Examples

``` r
P <- 50L
rt_p <- matrix(runif(2 * P, 0.9, 1.5), nrow = 2, ncol = P)
h <- matrix(10, nrow = 2, ncol = 3)
step1 <- cr_step_particles(
  kernel = c(0.2, 0.5, 0.3),
  gain = rt_p,
  history = h,
  n_strata = 2L,
  n_times = 1L,
  n_particles = P,
  particle_gain = TRUE
)
dim(step1$state)
#> [1]  6 50
```
