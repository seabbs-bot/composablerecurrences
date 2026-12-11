# Affine scale, shift, saturation, and clamping modifier

Applies `clamp(scale * v + shift, lower, upper)` (or saturating
Michaelis cap `cap * (scale * v + shift) / (cap + scale * v + shift)`
when `cap > 0`) at each recurrence step.

## Usage

``` r
cr_mod_scale_clamp(scale = 1, shift = 0, lower = -Inf, upper = Inf, cap = 0)
```

## Arguments

- scale:

  Numeric scale parameter (`1.0` by default).

- shift:

  Numeric additive shift parameter (`0.0` by default).

- lower:

  Numeric lower clamp bound (`-Inf` for unbounded).

- upper:

  Numeric upper clamp bound (`Inf` for unbounded).

- cap:

  Non-negative saturation cap (`0.0` for standard affine transform).

## Value

An object of class `c("cr_mod_scale_clamp", "cr_modifier")`.

## See also

Other recurrence:
[`cr_flow()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_flow.md),
[`cr_kernel()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_kernel.md),
[`cr_mod_allocate()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_allocate.md),
[`cr_mod_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_depletion.md),
[`cr_mod_recent_exp()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_recent_exp.md),
[`cr_mod_redistribute()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_redistribute.md),
[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md),
[`cr_recurrence_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md)

## Examples

``` r
cr_mod_scale_clamp(scale = 0.9, lower = 0, upper = 500)
#> $kind
#> [1] 3
#> 
#> $scale
#> [1] 0.9
#> 
#> $shift
#> [1] 0
#> 
#> $lower
#> [1] 0
#> 
#> $upper
#> [1] 500
#> 
#> $cap
#> [1] 0
#> 
#> attr(,"class")
#> [1] "cr_mod_scale_clamp" "cr_modifier"       
```
