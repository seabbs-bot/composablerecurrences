# Extract tidy posterior quantile trajectories from an SMC or SMC2 fit

Extract tidy posterior quantile trajectories from an SMC or SMC2 fit

## Usage

``` r
# S3 method for class 'cr_smc_fit'
as.data.frame(
  x,
  row.names = NULL,
  optional = FALSE,
  variable = c("rt", "infections", "expected_reports", "nowcast"),
  probs = c(0.05, 0.5, 0.95),
  ...
)
```

## Arguments

- x:

  A `"cr_smc_fit"` or `"cr_smc2_fit"` object.

- row.names:

  Unused; included for S3 generic compatibility.

- optional:

  Unused; included for S3 generic compatibility.

- variable:

  Character; `"rt"`, `"infections"`, `"expected_reports"`, or
  `"nowcast"`.

- probs:

  Numeric vector of quantile probabilities.

- ...:

  Additional unused arguments.

## Value

A `data.frame` with columns `stratum`, `time`, `variable`, `mean`, and
one column per requested quantile (`q5`, `q50`, `q95`, ...).

## See also

Other smc:
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_mixing_matrix()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mixing_matrix.md),
[`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md),
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md),
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/summary.cr_smc_fit.md)
