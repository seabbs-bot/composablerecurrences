# Run a susceptible-depletion renewal recurrence

Evaluates a single-pool susceptible-depletion renewal equation and
returns both the incidence trajectory and the remaining susceptible pool
per stratum.

## Usage

``` r
cr_recurrence_depletion(
  gi,
  rt,
  population,
  history = NULL,
  coupling = NULL,
  add = NULL,
  form = c("hazard", "floor", "truncate"),
  form_param = NULL
)
```

## Arguments

- gi:

  Numeric vector of generation-interval weights (lag 1 first).

- rt:

  Numeric vector (`T`, single stratum) or `S x T` matrix of reproduction
  numbers.

- population:

  Numeric scalar (shared) or length-`S` vector of initial susceptible
  populations.

- history:

  Optional pre-start history vector (`H`) or `S x H` matrix (`NULL` for
  zeros).

- coupling:

  Optional `S x S` numeric contact matrix (`NULL` for identity).

- add:

  Optional imported infections matching the shape of `rt`.

- form:

  Character depletion form: `"hazard"`, `"floor"`, or `"truncate"`.

- form_param:

  Positive heterogeneity exponent `alpha` (`1.0` by default for
  `"hazard"` and `"floor"`), or non-negative smoothing `kappa` for
  `"truncate"`.

## Value

Named list with `values` (vector or `S x T` matrix) and `final_pool`
(length-`S` numeric vector).

## See also

Other recurrence:
[`cr_flow()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_flow.md),
[`cr_kernel()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_kernel.md),
[`cr_mod_allocate()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_allocate.md),
[`cr_mod_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_depletion.md),
[`cr_mod_recent_exp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_recent_exp.md),
[`cr_mod_redistribute()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_redistribute.md),
[`cr_mod_scale_clamp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_scale_clamp.md),
[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md),
[`cr_recurrence_simple()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md)

## Examples

``` r
cr_recurrence_depletion(
  gi = c(0.2, 0.5, 0.3),
  rt = rep(1.6, 30),
  population = 10000,
  history = c(5, 7, 10)
)
#> $values
#>  [1]  11.19373  14.91412  18.46202  23.08188  29.07365  36.21017  45.21107
#>  [8]  56.20718  69.61028  85.85644 105.26740 128.18890 154.77961 184.96472
#> [15] 218.31283 253.88980 290.17940 325.05530 355.89871 379.88773 394.44249
#> [22] 397.74438 389.17071 369.48535 340.69829 305.63606 267.37642 228.73113
#> [29] 191.90565 158.37106
#> 
#> $final_pool
#> [1] 4170.194
#> 
```
