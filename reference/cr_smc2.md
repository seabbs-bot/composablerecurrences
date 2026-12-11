# Fit static hyperparameters and latent trajectories via SMC2

Runs sequential Monte Carlo squared (SMC2) in C over outer
hyperparameter particles
`theta = (sigma_global, sigma_local, phi, dispersion)` with inner
particle-filter marginal likelihoods and particle marginal
Metropolis-Hastings rejuvenation moves. Jointly infers global and local
stratum `R_t` innovation SDs, persistence, observation dispersion,
latent `R_{k,t}`, and right-truncated reporting-triangle nowcasts.

## Usage

``` r
cr_smc2(
  observations,
  gi,
  delay = 1,
  obs_type = c("auto", "cases", "triangle"),
  n_particles = 128L,
  max_particles = 4L * n_particles,
  min_accept_rate = 0.2,
  n_param_particles = 48L,
  n_rejuvenate = 2L,
  prior_lower = c(0, 0.01, 0.85, 2),
  prior_upper = c(0.15, 0.25, 1, 50),
  proposal_sd = NULL,
  mixing = "independent",
  epsilon = 0.1,
  population = NULL,
  r0 = 1,
  init_sd = 0.25,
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

  Integer initial number of inner state particles `P` per parameter
  particle (`128L` by default).

- max_particles:

  Integer upper bound on inner state particles when adaptively expanding
  during PMMH rejuvenation (`4L * n_particles` by default). Set equal to
  `n_particles` to keep the inner ensemble fixed.

- min_accept_rate:

  Numeric minimum PMMH rejuvenation acceptance rate in `[0, 1]` before
  doubling the inner particle count up to `max_particles` following
  Chopin, Jacob, and Papaspiliopoulos (2013) (`0.2` by default).

- n_param_particles:

  Integer number of outer hyperparameter particles `M >= 4L` (`48L` by
  default).

- n_rejuvenate:

  Integer number of PMMH rejuvenation sweeps after outer resampling
  (`2L` by default).

- prior_lower:

  Named or length-4 numeric vector giving uniform prior lower bounds for
  `(sigma_global, sigma_local, phi, dispersion)`. Defaults to
  `c(0.0, 0.01, 0.85, 2.0)` for Negative Binomial counts; set the fourth
  entry of both bounds to `0.0` for Poisson.

- prior_upper:

  Named or length-4 numeric vector giving uniform prior upper bounds for
  `(sigma_global, sigma_local, phi, dispersion)`. Defaults to
  `c(0.15, 0.25, 1.0, 50.0)`.

- proposal_sd:

  Optional length-4 numeric vector of random-walk MH proposal SDs
  (defaults to `0.18 * (prior_upper - prior_lower)`).

- mixing:

  Character (`"independent"`, `"assortative"`, `"custom"`) or an `S x S`
  contact matrix.

- epsilon:

  Numeric mixing fraction in `[0, 1]` when `mixing = "assortative"`.

- population:

  Optional scalar or length-`S` susceptible population for hazard
  depletion (`NULL` for an undepleted renewal process).

- r0:

  Initial reproduction number (scalar or length-`S` vector).

- init_sd:

  Initial `log R_{k,0}` prior SD (`0.25` by default).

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

An S3 object of class `c("cr_smc2_fit", "cr_smc_fit")` containing
`theta_draws` (`4 x M` matrix with rownames), `log_evidence`,
`outer_ess`, `accept_rate`, `initial_n_particles`, `n_expansions`, the
expanded final `n_particles`, and smoothed latent state and nowcast
draws.

## See also

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs-bot.github.io/composablerecurrences/reference/as.data.frame.cr_smc_fit.md),
[`cr_mixing_matrix()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mixing_matrix.md),
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md),
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md),
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs-bot.github.io/composablerecurrences/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs-bot.github.io/composablerecurrences/reference/summary.cr_smc_fit.md)

## Examples

``` r
set.seed(99)
gi <- c(0.25, 0.5, 0.25)
delay <- c(0.4, 0.4, 0.2)
inf <- cr_recurrence_simple(gi, rt = rep(1.2, 20), history = c(10, 11, 12))
obs <- rpois(20, cr_convolve(inf, delay))
fit2 <- cr_smc2(
  obs,
  gi = gi,
  delay = delay,
  n_particles = 80L,
  n_param_particles = 20L,
  n_rejuvenate = 1L,
  prior_lower = c(0, 0.01, 0.99, 0),
  prior_upper = c(0, 0.25, 1.0, 0)
)
summary(fit2)
#> $log_lik
#> [1] -65.92407
#> 
#> $min_ess
#> [1] 32.42134
#> 
#> $theta
#>      parameter       mean          sd         q5        q50       q95
#> 1 sigma_global 0.00000000 0.000000000 0.00000000 0.00000000 0.0000000
#> 2  sigma_local 0.07102546 0.043265598 0.03024417 0.05761191 0.1437046
#> 3          phi 0.99572797 0.002958675 0.99059595 0.99647061 0.9984720
#> 4   dispersion 0.00000000 0.000000000 0.00000000 0.00000000 0.0000000
#> 
#> $rt_tail
#>    stratum time variable     mean       q5      q50      q95
#> 16       1   16       rt 1.281147 1.202510 1.266254 1.413758
#> 17       1   17       rt 1.256141 1.149893 1.247458 1.361115
#> 18       1   18       rt 1.226730 1.096450 1.234907 1.363779
#> 19       1   19       rt 1.224779 1.095309 1.239417 1.395954
#> 20       1   20       rt 1.234634 1.085122 1.227513 1.352100
#> 
#> $infections_tail
#>    stratum time   variable     mean       q5      q50       q95
#> 16       1   16 infections 58.24312 51.21948 58.65676  62.02772
#> 17       1   17 infections 64.75186 58.00780 64.58339  73.10437
#> 18       1   18 infections 71.23397 65.33310 70.59478  79.26433
#> 19       1   19 infections 79.22947 70.26450 77.85871  91.15235
#> 20       1   20 infections 88.45610 74.21249 89.61766 102.29085
#> 
```
