# Specify a multi-pool flow inside a depletion modifier

Defines a flow between susceptible or compartment pools (`0L` denotes an
external source or sink outside the tracked pools) for
[`cr_mod_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_depletion.md).

## Usage

``` r
cr_flow(from, to, demand, form = c("hazard", "share", "truncate"), kappa = 0)
```

## Arguments

- from:

  Integer source pool index (`0L` for births or inflow from outside, or
  `1..n_pools`).

- to:

  Integer destination pool index (`0L` for deaths or outflow, or
  `1..n_pools`, distinct from `from`).

- demand:

  Numeric scalar, per-stratum vector, time vector, or `S x T` matrix
  giving the flow demand or hazard rate.

- form:

  Character; `"hazard"`, `"share"`, or `"truncate"`.

- kappa:

  Non-negative smoothing parameter when `form = "truncate"` (`0` for an
  exact minimum).

## Value

An object of class `"cr_flow"`.

## See also

Other recurrence:
[`cr_kernel()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_kernel.md),
[`cr_mod_allocate()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_allocate.md),
[`cr_mod_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_depletion.md),
[`cr_mod_recent_exp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_recent_exp.md),
[`cr_mod_redistribute()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_redistribute.md),
[`cr_mod_scale_clamp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_scale_clamp.md),
[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md),
[`cr_recurrence_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md)

## Examples

``` r
cr_flow(from = 1L, to = 2L, demand = 0.02, form = "share")
#> $from
#> [1] 1
#> 
#> $to
#> [1] 2
#> 
#> $form
#> [1] 4
#> 
#> $kappa
#> [1] 0
#> 
#> $demand
#> [1] 0.02
#> 
#> attr(,"class")
#> [1] "cr_flow"
```
