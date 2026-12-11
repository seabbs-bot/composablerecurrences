# Susceptible and multi-compartment depletion modifier

Creates a depletion stage for
[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md)
and
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md),
supporting hazard, floor, or smooth-truncate draws, multi-pool
vaccination or waning flows, and optional overflow queueing.

## Usage

``` r
cr_mod_depletion(
  population,
  form = c("hazard", "floor", "truncate", "none"),
  n_pools = 1L,
  into_pool = 0L,
  queue_overflow = FALSE,
  form_param = NULL,
  weights = NULL,
  init_pools = NULL,
  flows = list()
)
```

## Arguments

- population:

  Numeric scalar, per-stratum vector, time vector, or `S x T` matrix
  giving the scaling population size.

- form:

  Character draw form: `"hazard"`, `"floor"`, `"truncate"`, or `"none"`
  (flow-only compartment transition without drawing infections).

- n_pools:

  Integer number of tracked pools per stratum (`>= 1L`).

- into_pool:

  Integer `0L` (draw depletes pools) or `1..n_pools` (draw fills that
  pool).

- queue_overflow:

  Logical; when `form = "truncate"`, hold excess demand in a per-stratum
  queue across steps.

- form_param:

  Positive heterogeneity exponent `alpha` for `"hazard"` and `"floor"`
  (`1.0` for standard homogeneous mixing), or smoothing `kappa` (`>= 0`)
  for `"truncate"`.

- weights:

  Optional numeric vector of length `n_pools` giving relative
  susceptibility weights across pools.

- init_pools:

  Optional numeric vector (`n_pools` for 1 stratum) or `S x n_pools`
  matrix of initial pool counts.

- flows:

  Optional list of
  [`cr_flow()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_flow.md)
  objects.

## Value

An object of class `c("cr_mod_depletion", "cr_modifier")`.

## See also

Other recurrence:
[`cr_flow()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_flow.md),
[`cr_kernel()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_kernel.md),
[`cr_mod_allocate()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_allocate.md),
[`cr_mod_recent_exp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_recent_exp.md),
[`cr_mod_redistribute()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_redistribute.md),
[`cr_mod_scale_clamp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_scale_clamp.md),
[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md),
[`cr_recurrence_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md)

## Examples

``` r
cr_mod_depletion(population = c(50000, 80000), form = "hazard")
#> $kind
#> [1] 0
#> 
#> $population
#> [1] 50000 80000
#> 
#> $n_pools
#> [1] 1
#> 
#> $draw_form
#> [1] 1
#> 
#> $into_pool
#> [1] 0
#> 
#> $queue_overflow
#> [1] 0
#> 
#> $form_param
#> [1] 1
#> 
#> $weights
#> NULL
#> 
#> $init_pools
#> NULL
#> 
#> $flows
#> list()
#> 
#> attr(,"class")
#> [1] "cr_mod_depletion" "cr_modifier"     
```
