# Specify a discrete lag kernel with explicit shape and time indexing

Constructs an explicit kernel descriptor for
[`cr_recurrence()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence.md),
[`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md),
[`cr_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_contributions.md),
and
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md).

## Usage

``` r
cr_kernel(
  weights,
  time_varying = FALSE,
  per_stratum = FALSE,
  indexing = c("secondary", "primary")
)
```

## Arguments

- weights:

  Numeric vector (`L`), matrix (`S x L` when `per_stratum = TRUE`, or
  `L x T` when `time_varying = TRUE`), or 3D array (`S x L x T`).

- time_varying:

  Logical; whether the trailing dimension indexes discrete time.

- per_stratum:

  Logical; whether the leading dimension indexes strata.

- indexing:

  Character; `"secondary"` (indexed by output or report time) or
  `"primary"` (indexed by cohort or onset time) when
  `time_varying = TRUE`.

## Value

An object of class `"cr_kernel"`.

## See also

Other recurrence:
[`cr_flow()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_flow.md),
[`cr_mod_allocate()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_allocate.md),
[`cr_mod_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_depletion.md),
[`cr_mod_recent_exp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_recent_exp.md),
[`cr_mod_redistribute()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_redistribute.md),
[`cr_mod_scale_clamp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_scale_clamp.md),
[`cr_recurrence()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence.md),
[`cr_recurrence_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_depletion.md),
[`cr_recurrence_simple()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_simple.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md)

Other convolution:
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_contributions.md),
[`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md),
[`cr_table_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_table_contributions.md)

## Examples

``` r
cr_kernel(c(0.2, 0.5, 0.3))
#> [[1]]
#> [1] 0
#> 
#> [[2]]
#> [1] 3
#> 
#> [[3]]
#> [1] 0
#> 
#> [[4]]
#> [1] 0
#> 
#> [[5]]
#> [1] 0.2 0.5 0.3
#> 
#> attr(,"class")
#> [1] "cr_kernel"
```
