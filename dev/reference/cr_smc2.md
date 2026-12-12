# Fit static hyperparameters and latent trajectories via SMC2

Runs sequential Monte Carlo squared (SMC2) in trimmed Julia over outer
hyperparameter particles
`theta = (sigma_global, sigma_local, phi1..phip, dispersion)` with inner
particle-filter marginal likelihoods and particle marginal
Metropolis-Hastings rejuvenation moves. Supports empirical
weighted-covariance random-walk, Chopin independent Gaussian, or
diagonal random-walk MH proposals, blocked day-of-week effect
estimation, delay chains, AR(`p`) dynamics, and adaptive inner-particle
expansion.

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
  ar_order = 1L,
  prior_lower = NULL,
  prior_upper = NULL,
  proposal = c("rw_cov", "independent", "rw_diag"),
  proposal_scale = NULL,
  proposal_sd = NULL,
  mixing = "independent",
  epsilon = 0.1,
  population = NULL,
  r0 = 1,
  init_sd = 0.25,
  ascertainment = 1,
  truncation = NULL,
  dow_effect = NULL,
  week_effect = FALSE,
  week_length = 7L,
  start_dow = 1L,
  dow_prior_sd = 0.35,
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

- ar_order:

  Integer autoregressive order `p >= 1L` for `log R_{k,t}` (`1L` by
  default).

- prior_lower:

  Named or length-`3 + ar_order` numeric vector giving uniform prior
  lower bounds for
  `(sigma_global, sigma_local, phi1..phip, dispersion)`. Defaults to
  `c(0.0, 0.01, 0.85, 2.0)` when `ar_order == 1L`. The final entry
  (`dispersion`) must be strictly positive (`> 0`).

- prior_upper:

  Named or length-`3 + ar_order` numeric vector giving uniform prior
  upper bounds (`c(0.15, 0.25, 1.0, 50.0)` when `ar_order == 1L`).

- proposal:

  Character MH proposal kernel for core parameters: `"rw_cov"`
  (empirical weighted-covariance random walk, default), `"independent"`
  (Chopin independent Gaussian fit), or `"rw_diag"` (diagonal random
  walk).

- proposal_scale:

  Optional positive multiplier for the MH proposal scale (`NULL` uses
  theoretical defaults `2.38 / sqrt(d_free)` for `"rw_cov"` and `1.0`
  otherwise).

- proposal_sd:

  Optional length-`3 + ar_order` numeric vector of positive random-walk
  MH proposal SDs used by `"rw_diag"`.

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

- truncation:

  Optional numeric right-truncation delay PMF (lag 0 first) used for
  right-truncated nowcasting when `obs_type = "cases"`. Disallowed when
  `obs_type = "triangle"`.

- dow_effect:

  Optional positive day-of-week multiplier vector of length `W >= 2L`
  (normalised internally to mean `1.0`).

- week_effect:

  Logical; estimate a zero-sum softmax day-of-week cycle of length
  `week_length` alongside `theta` (`FALSE` by default).

- week_length:

  Integer cycle length `W >= 2L` when `week_effect = TRUE` (`7L` by
  default).

- start_dow:

  Integer 1-based day index in `1..W` for the first report step (`1L` by
  default).

- dow_prior_sd:

  Positive Normal prior SD on zero-sum day-of-week log effects when
  `week_effect = TRUE` (`0.35` by default).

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

An S3 object of class `c("cr_smc2_fit", "cr_smc_fit")` containing
`theta_draws` (`(3 + ar_order) x M`), optional `dow_draws` (`W x M`),
`log_evidence`, `outer_ess`, `accept_rate`, `initial_n_particles`,
`n_expansions`, the expanded final `n_particles`, and smoothed latent
state and nowcast draws.

## See also

Other smc:
[`as.data.frame.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/as.data.frame.cr_smc_fit.md),
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_mixing_matrix()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mixing_matrix.md),
[`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md),
[`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md),
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md),
[`print.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/print.cr_smc_fit.md),
[`summary.cr_smc_fit()`](https://seabbs.github.io/composablerecurrences/dev/reference/summary.cr_smc_fit.md)

## Examples

``` r
set.seed(99)
gi <- c(0.25, 0.5, 0.25)
delay <- c(0.4, 0.4, 0.2)
inf <- cr_recurrence_simple(gi, rt = rep(1.2, 20), history = c(10, 11, 12))
obs <- stats::rnbinom(20, mu = cr_convolve(inf, delay), size = 12)
fit2 <- cr_smc2(
  obs,
  gi = gi,
  delay = delay,
  n_particles = 64L,
  n_param_particles = 16L,
  n_rejuvenate = 1L
)
summary(fit2)
#> $log_lik
#> [1] -78.80362
#> 
#> $min_ess
#> [1] 40.98708
#> 
#> $theta
#>      parameter        mean         sd         q5         q50        q95
#> 1 sigma_global  0.07599793 0.02670663 0.05179051  0.06204986  0.1133811
#> 2  sigma_local  0.12180867 0.04086216 0.05258626  0.15162122  0.1570430
#> 3          phi  0.88156758 0.01185384 0.87096404  0.87909018  0.9003900
#> 4   dispersion 13.22048647 7.22269214 9.57213577 10.31066184 27.9756005
#> 
#> $dow
#> NULL
#> 
#> $rt_tail
#>    stratum time variable     mean        q5      q50      q95
#> 16       1   16       rt 1.133517 0.9043466 1.117742 1.407312
#> 17       1   17       rt 1.142437 0.9126658 1.117656 1.380190
#> 18       1   18       rt 1.140303 0.8966293 1.134875 1.380811
#> 19       1   19       rt 1.182708 0.9384033 1.133032 1.470202
#> 20       1   20       rt 1.270440 0.8912594 1.215582 1.829728
#> 
#> $infections_tail
#>    stratum time   variable     mean       q5      q50       q95
#> 16       1   16 infections 47.45921 39.06648 47.16534  56.01836
#> 17       1   17 infections 50.92940 40.92142 50.15305  64.82261
#> 18       1   18 infections 54.14712 40.40741 52.60895  70.25169
#> 19       1   19 infections 60.13888 44.43295 56.99293  80.43485
#> 20       1   20 infections 70.13770 42.92181 66.79350 103.29454
#> 
```
