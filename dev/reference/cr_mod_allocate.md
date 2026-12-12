# Grouped capacity or total allocation modifier

Scales outputs within disjoint groups of strata so each group's sum
matches a target total.

## Usage

``` r
cr_mod_allocate(groups, totals)
```

## Arguments

- groups:

  List of 1-based integer vectors partitioning or selecting strata into
  disjoint groups.

- totals:

  Numeric scalar, per-group vector, time vector, or `n_groups x T`
  matrix of target totals.

## Value

An object of class `c("cr_mod_allocate", "cr_modifier")`.

## See also

Other recurrence:
[`cr_flow()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_flow.md),
[`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md),
[`cr_mod_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_depletion.md),
[`cr_mod_recent_exp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_recent_exp.md),
[`cr_mod_redistribute()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_redistribute.md),
[`cr_mod_scale_clamp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_scale_clamp.md),
[`cr_recurrence()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence.md),
[`cr_recurrence_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md)

## Examples

``` r
cr_mod_allocate(list(c(1L, 2L), 3L), totals = c(100, 50))
#> $kind
#> [1] 2
#> 
#> $n_groups
#> [1] 2
#> 
#> $offsets
#> [1] 0 2 3
#> 
#> $strata
#> [1] 0 1 2
#> 
#> $totals
#> [1] 100  50
#> 
#> attr(,"class")
#> [1] "cr_mod_allocate" "cr_modifier"    
```
