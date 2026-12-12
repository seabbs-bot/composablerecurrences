# Compose a chain of discrete delay PMFs

Convolves two or more discrete delay probability mass functions per
stratum into a single normalised delay distribution via
`cr_compose_delays`.

## Usage

``` r
cr_compose_delays(delays, n_strata = NULL)
```

## Arguments

- delays:

  List of numeric vectors (length `L_k`) or `S x L_k` matrices
  representing consecutive delay stages.

- n_strata:

  Optional integer number of strata `S` (inferred from matrix rows or
  defaults to `1L`).

## Value

Normalised numeric vector (when `n_strata == 1L` and all inputs are
vectors) or `S x L_out` matrix.

## See also

Other convolution:
[`cr_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_contributions.md),
[`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md),
[`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md),
[`cr_table_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_table_contributions.md)

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/as.data.frame.cr_smc_fit.md),
[`cr_mixing_matrix()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mixing_matrix.md),
[`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md),
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md),
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/summary.cr_smc_fit.md)

## Examples

``` r
cr_compose_delays(list(c(0.4, 0.6), c(0.3, 0.5, 0.2)))
#> [1] 0.12 0.38 0.38 0.12
```
