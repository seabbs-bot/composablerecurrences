# Fit a real-time multi-strata renewal and reporting-triangle model via SMC

Estimates latent time-varying reproduction numbers `R_{k,t}`,
infections, expected reports, and optional right-truncated
reporting-triangle nowcasts across `S` coupled strata using a C-level
bootstrap particle filter backed by `cr_recurrence_step_particles` and
`cr_contributions`.

## Usage

``` r
cr_smc(
  observations,
  gi,
  delay = 1,
  obs_type = c("auto", "cases", "triangle"),
  n_particles = 500L,
  mixing = "independent",
  epsilon = 0.1,
  population = NULL,
  sigma_global = 0,
  sigma_local = 0.08,
  phi = 1,
  r0 = 1,
  init_sd = 0.25,
  dispersion = 10,
  ascertainment = 1,
  history = NULL,
  imports = NULL,
  ess_threshold = 0.5,
  nowcast_draws = 100L
)
```

## Arguments

- observations:

  Observed data:

  - Aggregated counts (`obs_type = "cases"`): numeric vector (`T`) for
    one stratum or `S x T` matrix (`NA` allowed for missing or forecast
    steps).

  - Right-truncated reporting triangle (`obs_type = "triangle"`):
    `L_d x T` matrix (1 stratum) or `S x L_d x T` 3D array indexed by
    primary onset time, with lag 0 in row 1 (`s + l > T` unreported
    cells may be `0` or `NA`).

- gi:

  Numeric generation-interval PMF (lag 1 first).

- delay:

  Numeric reporting-delay PMF (lag 0 first): vector of length `L_d` or
  `S x L_d` matrix.

- obs_type:

  Character; `"auto"` (detects 3D or `triangle` vs aggregated cases),
  `"cases"`, or `"triangle"`.

- n_particles:

  Integer number of particles `P >= 10L`.

- mixing:

  Character (`"independent"`, `"assortative"`, `"custom"`) or an `S x S`
  contact matrix.

- epsilon:

  Numeric mixing fraction in `[0, 1]` when `mixing = "assortative"`.

- population:

  Optional scalar or length-`S` susceptible population for hazard
  depletion (`NULL` for an undepleted renewal process).

- sigma_global:

  Non-negative SD of shared daily `log R_t` shocks across all strata.

- sigma_local:

  Non-negative SD of stratum-specific daily `log R_{k,t}` innovations.

- phi:

  Autoregressive persistence in `(0, 1]` on `log R_{k,t}` (`1.0` gives a
  random walk; `< 1` reverts towards `log(r0)`).

- r0:

  Initial reproduction number (scalar or length-`S` vector).

- init_sd:

  Initial `log R_{k,0}` prior SD (`0.25` by default).

- dispersion:

  Observation overdispersion (`0` for Poisson, `> 0` for Negative
  Binomial size parameter `phi`; `10.0` Negative Binomial by default).

- ascertainment:

  Scalar or length-`S` reporting probability in `(0, 1]`.

- history:

  Optional pre-start infection seed (`S x H` matrix or vector). When
  `NULL`, an exponential seed is computed via
  [`cr_growth()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_growth.md)
  from initial observations and `r0`.

- imports:

  Optional `S x T` matrix (or vector) of imported infections.

- ess_threshold:

  Resampling trigger as a fraction of `n_particles` in `(0, 1]` (`0.5`
  by default).

- nowcast_draws:

  Integer number of posterior predictive nowcast draws (`100L` by
  default; `0L` to skip nowcasting).

## Value

An S3 object of class `"cr_smc_fit"` containing marginal `log_lik`,
`ess`, posterior draws (`rt_draws`, `infections_draws`,
`expected_reports_draws`, `nowcast_draws`), and terminal particle state
for online updating via
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md).

## See also

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs-bot.github.io/composablerecurrences/reference/as.data.frame.cr_smc_fit.md),
[`cr_mixing_matrix()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mixing_matrix.md),
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md),
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md),
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs-bot.github.io/composablerecurrences/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs-bot.github.io/composablerecurrences/reference/summary.cr_smc_fit.md)

## Examples

``` r
set.seed(42)
gi <- c(0.2, 0.5, 0.3)
delay <- c(0.3, 0.5, 0.2)
inf <- cr_recurrence_simple(gi, rt = rep(1.25, 25), history = c(8, 9, 10))
obs <- rpois(25, cr_convolve(inf, delay))
fit <- cr_smc(obs, gi = gi, delay = delay, n_particles = 200L)
fit
#> <cr_smc_fit> 1 strata x 25 time steps (aggregated cases, 200 particles)
#>   Marginal log-likelihood: -98.49 | Min/median ESS: 73.0 / 128.2
```
