# Spatial or inter-strata redistribution modifier

Creates a spatial movement or post-draw redistribution stage using
either a column-stochastic movement matrix (`intensity = NULL`) or an
off-diagonal movement kernel scaled by a time- or stratum-varying
`intensity`.

## Usage

``` r
cr_mod_redistribute(matrix, intensity = NULL)
```

## Arguments

- matrix:

  Numeric `S x S` movement matrix or kernel.

- intensity:

  Optional scalar, per-stratum vector, time vector, or `S x T` matrix of
  movement intensities (`NULL` for a direct matrix multiply).

## Value

An object of class `c("cr_mod_redistribute", "cr_modifier")`.

## See also

Other recurrence:
[`cr_flow()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_flow.md),
[`cr_kernel()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_kernel.md),
[`cr_mod_allocate()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_allocate.md),
[`cr_mod_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_depletion.md),
[`cr_mod_recent_exp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_recent_exp.md),
[`cr_mod_scale_clamp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_scale_clamp.md),
[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md),
[`cr_recurrence_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md)

## Examples

``` r
m <- matrix(c(0.95, 0.05, 0.05, 0.95), nrow = 2)
cr_mod_redistribute(m)
#> $kind
#> [1] 1
#> 
#> $matrix
#>      [,1] [,2]
#> [1,] 0.95 0.05
#> [2,] 0.05 0.95
#> 
#> $intensity
#> NULL
#> 
#> attr(,"class")
#> [1] "cr_mod_redistribute" "cr_modifier"        
```
