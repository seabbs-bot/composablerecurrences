# Online real-time update of a fitted SMC or SMC2 model with new observations

Advances the terminal particle ensemble (`final_state`, `final_log_rt`,
and `final_delay_tail`) forward across newly arrived aggregated case
steps without refitting earlier history.

## Usage

``` r
cr_update(fit, new_observations, imports = NULL)
```

## Arguments

- fit:

  A `"cr_smc_fit"` or `"cr_smc2_fit"` object from
  [`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md)
  or
  [`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md)
  fitted to aggregated case counts.

- new_observations:

  Numeric vector (`T_new` for `S = 1`, or `S` for a single new step
  across `S` strata when `n_strata > 1`) or `S x T_new` matrix of new
  case observations.

- imports:

  Optional `S x T_new` matrix (or vector) of new imported infections.

## Value

An updated `"cr_smc_fit"` object covering the combined window, with
cumulative `log_lik`, updated terminal particle state, and advanced
day-of-week index.

## See also

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/as.data.frame.cr_smc_fit.md),
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_mixing_matrix()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mixing_matrix.md),
[`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md),
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md),
[`print.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/summary.cr_smc_fit.md)

## Examples

``` r
set.seed(7)
gi <- c(0.3, 0.5, 0.2)
inf <- cr_recurrence_simple(gi, rt = rep(1.2, 18), history = c(6, 7, 8))
obs <- stats::rnbinom(18, mu = inf, size = 12)
fit1 <- cr_smc(obs[1:14], gi = gi, delay = 1.0, n_particles = 150L)
fit2 <- cr_update(fit1, obs[15:18])
fit2$n_times
#> [1] 18
```
