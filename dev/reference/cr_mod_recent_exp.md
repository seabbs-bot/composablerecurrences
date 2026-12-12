# Recent-incidence exponential feedback modifier

Multiplies step demand by `exp(coeff * sum_l weights[l] * y_{t - l})`,
modelling behavioural dampening or self-excitation from recent outputs.

## Usage

``` r
cr_mod_recent_exp(weights, coeff)
```

## Arguments

- weights:

  Numeric vector of lag weights (lag 1 first).

- coeff:

  Numeric feedback coefficient (negative for behavioural dampening).

## Value

An object of class `c("cr_mod_recent_exp", "cr_modifier")`.

## See also

Other recurrence:
[`cr_flow()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_flow.md),
[`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md),
[`cr_mod_allocate()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_allocate.md),
[`cr_mod_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_depletion.md),
[`cr_mod_redistribute()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_redistribute.md),
[`cr_mod_scale_clamp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_scale_clamp.md),
[`cr_recurrence()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence.md),
[`cr_recurrence_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md)

## Examples

``` r
cr_mod_recent_exp(weights = c(0.5, 0.3, 0.2), coeff = -0.01)
#> $kind
#> [1] 4
#> 
#> $weights
#> [1] 0.5 0.3 0.2
#> 
#> $coeff
#> [1] -0.01
#> 
#> attr(,"class")
#> [1] "cr_mod_recent_exp" "cr_modifier"      
```
