# Summarise posterior hyperparameters and terminal trajectories

Summarise posterior hyperparameters and terminal trajectories

## Usage

``` r
# S3 method for class 'cr_smc_fit'
summary(object, probs = c(0.05, 0.5, 0.95), ...)
```

## Arguments

- object:

  A `"cr_smc_fit"` or `"cr_smc2_fit"` object.

- probs:

  Numeric vector of posterior quantile probabilities.

- ...:

  Additional unused arguments.

## Value

A named list with `log_lik`, `min_ess`, `theta` (`data.frame` for
`cr_smc2_fit` fits or `NULL`), `rt_tail`, and `infections_tail`.

## See also

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs-bot.github.io/composablerecurrences/reference/as.data.frame.cr_smc_fit.md),
[`cr_mixing_matrix()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mixing_matrix.md),
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md),
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md),
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md),
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs-bot.github.io/composablerecurrences/reference/print.cr_smc_fit.md)
