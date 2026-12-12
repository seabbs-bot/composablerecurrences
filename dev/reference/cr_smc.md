# Fit a real-time multi-strata renewal and reporting-triangle model via SMC

Estimates latent time-varying reproduction numbers `R_{k,t}`,
infections, expected reports, and optional right-truncated nowcasts
across `S` coupled strata using a trimmed-Julia Negative Binomial
bootstrap particle filter.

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
  truncation = NULL,
  dow_effect = NULL,
  start_dow = 1L,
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

  Numeric reporting-delay PMF (lag 0 first: vector `L_d` or `S x L_d`
  matrix), or a list of delay PMFs chaining multiple `EpiNow2`-style
  delay stages (`pre_delay` + reporting `delay` for reporting triangles,
  or composed into a single PMF for daily cases).

- obs_type:

  Character; `"auto"` (selects `"triangle"` for 3D reporting triangles
  vs `"cases"` for 1D/2D aggregated cases), `"cases"`, or `"triangle"`.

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

  Numeric scalar or length-`p` AR(`p`) persistence coefficients on
  `log R_{k,t}` (`1.0` gives an AR(1) random walk; must satisfy
  Schur-Cohn stability).

- r0:

  Initial reproduction number (scalar or length-`S` vector).

- init_sd:

  Initial `log R_{k,0}` prior SD (`0.25` by default).

- dispersion:

  Strictly positive Negative Binomial size parameter (`> 0`; `10.0` by
  default).

- ascertainment:

  Scalar or length-`S` reporting probability in `(0, 1]`.

- truncation:

  Optional numeric right-truncation delay PMF (lag 0 first) used for
  right-truncated nowcasting when `obs_type = "cases"`. Disallowed when
  `obs_type = "triangle"`.

- dow_effect:

  Optional positive day-of-week multiplier vector of length `W >= 2L`
  (normalised internally to mean `1.0`).

- start_dow:

  Integer 1-based day index in `1..W` for the first report step (`1L` by
  default).

- history:

  Optional pre-start infection seed (`S x H` matrix or vector). When
  `NULL`, an exponential seed is computed via
  [`cr_growth()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_growth.md)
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
(`final_state`, `S x ar_order x P` `final_log_rt`, `final_delay_tail`)
for online updating via
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md).

## See also

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/as.data.frame.cr_smc_fit.md),
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_mixing_matrix()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mixing_matrix.md),
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md),
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/summary.cr_smc_fit.md)

## Examples

``` r
set.seed(42)
gi <- c(0.2, 0.5, 0.3)
delay <- c(0.3, 0.5, 0.2)
inf <- cr_recurrence_simple(gi, rt = rep(1.25, 25), history = c(8, 9, 10))
obs <- stats::rnbinom(25, mu = cr_convolve(inf, delay), size = 12)
fit <- cr_smc(obs, gi = gi, delay = delay, n_particles = 200L)
fit
#> <cr_smc_fit> 1 strata x 25 time steps (aggregated cases, 200 particles)
#>   Marginal log-likelihood: -101.81 | Min/median ESS: 70.5 / 134.2
```
