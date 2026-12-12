# Build a multi-strata contact or spatial mixing matrix

Constructs a clean `S x S` mixing matrix for multi-location or
age-stratified real-time `R_t` estimation.

## Usage

``` r
cr_mixing_matrix(
  n_strata,
  mixing = c("independent", "assortative", "custom"),
  epsilon = 0.1,
  weights = NULL,
  matrix = NULL
)
```

## Arguments

- n_strata:

  Integer number of strata `S >= 1L`.

- mixing:

  Character mixing structure:

  - `"independent"`: identity matrix (`S x S`).

  - `"assortative"`: `(1 - epsilon) * I + epsilon / S` (or weighted by
    `weights` when supplied), keeping a share `1 - epsilon` within each
    stratum and distributing `epsilon` across strata.

  - `"custom"`: validates and normalises a user-supplied `matrix`.

- epsilon:

  Numeric mixing fraction in `[0, 1]` when `mixing = "assortative"`
  (`0.1` by default).

- weights:

  Optional positive length-`S` attraction weights (for example
  population sizes) used to distribute off-diagonal mixing when
  `mixing = "assortative"`.

- matrix:

  Numeric `S x S` contact matrix when `mixing = "custom"`.

## Value

Numeric `S x S` matrix.

## See also

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/as.data.frame.cr_smc_fit.md),
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md),
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md),
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/summary.cr_smc_fit.md)

## Examples

``` r
cr_mixing_matrix(3L, mixing = "assortative", epsilon = 0.15)
#>      [,1] [,2] [,3]
#> [1,] 0.90 0.05 0.05
#> [2,] 0.05 0.90 0.05
#> [3,] 0.05 0.05 0.90
```
