# Run a linear or coupled renewal recurrence without modifiers

Evaluates a discrete-time renewal equation
`y_t = R_t * (C * sum_l g_l y_{t-l}) + add_t` across one or more strata.

## Usage

``` r
cr_recurrence_simple(gi, rt, history = NULL, coupling = NULL, add = NULL)
```

## Arguments

- gi:

  Numeric vector of generation-interval weights (lag 1 first).

- rt:

  Numeric vector (`T`, single stratum) or `S x T` matrix of reproduction
  numbers.

- history:

  Optional pre-start history vector (`H`) or `S x H` matrix (`NULL` for
  zeros).

- coupling:

  Optional `S x S` numeric contact matrix (`NULL` for identity).

- add:

  Optional imported infections matching the shape of `rt`.

## Value

Numeric vector (if `rt` is a vector and `coupling = NULL`) or `S x T`
matrix.

## See also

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
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md)

## Examples

``` r
cr_recurrence_simple(
  c(0.2, 0.5, 0.3),
  rt = rep(1.3, 20),
  history = c(5, 6, 8)
)
#>  [1]  7.93000  9.60180 10.77097 12.13432 13.90075 15.70218 17.85044 20.26883
#>  [9] 22.99654 26.11551 29.64262 33.65081 38.20197 43.36616 49.23030 55.88665
#> [17] 63.44303 72.02132 81.75930 92.81406
```
