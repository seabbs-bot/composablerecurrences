# Real-time Rt estimation, nowcasting, and SMC2

`composablerecurrences` runs its Negative Binomial sequential Monte
Carlo engine
([`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md),
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md),
and
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md))
directly inside the trimmed-Julia shared library
`libcomposablerecurrences` (`clib-v0.2.0`), exposed via thin R `.Call`
wrappers. It provides coupled multi-strata \\R\_{k,t}\\ estimation,
`EpiNow2`-style multi-stage delay chains
([`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md)),
AR(\\p\\) persistence, day-of-week multipliers, empirical-covariance and
independent PMMH proposals, and right-truncated reporting-triangle or
daily-case nowcasting.

``` r

library(composablerecurrences)
library(dplyr)
library(ggplot2)
library(tidyr)
```

## Coupled multi-location dynamics

Across \\S\\ strata,
[`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md)
models latent log reproduction numbers with shared global shocks
\\\eta_t\\ and local stratum innovations \\\varepsilon\_{k,t}\\:

\\ \log R\_{k,t} = \mu_k + \sum\_{j=1}^{p} \phi_j (\log R\_{k,t-j} -
\mu_k) + \eta_t + \varepsilon\_{k,t}, \\

with \\\mu_k = \log R\_{k,0}\\, \\\eta_t \sim \mathcal{N}(0,
\sigma\_{\text{global}}^2)\\, and \\\varepsilon\_{k,t} \sim
\mathcal{N}(0, \sigma\_{\text{local}}^2)\\. Observations use a strictly
Negative Binomial likelihood (`dispersion > 0`) for both aggregated
daily cases (`obs_type = "cases"`, supporting `NA` forecast steps and
`truncation` PMF nowcasting) and right-truncated reporting triangles
(`obs_type = "triangle"`).

Let us simulate a 28-day outbreak across two coupled locations observed
via a right-truncated 5-lag reporting triangle on day 28.

Click to expand for simulation setup

``` r

set.seed(2026)
gi <- c(0.15, 0.45, 0.25, 0.15)
delay <- c(0.10, 0.30, 0.30, 0.20, 0.10)
mix <- cr_mixing_matrix(2L, mixing = "assortative", epsilon = 0.08)
pop <- c(40000, 25000)

days <- 1:28
rt_true <- rbind(
  1.5 - 0.65 * pmin(pmax((days - 14) / 6, 0), 1),
  1.25 - 0.35 * pmin(pmax((days - 16) / 6, 0), 1)
)
seed <- cr_growth(
  gi = gi, r0 = rt_true[, 1], coupling = mix,
  initial_infections = 45, n_history = length(gi)
)$history

sim <- cr_recurrence_depletion(
  gi = gi, rt = rt_true, population = pop, history = seed, coupling = mix
)

tri_eventual <- cr_contributions(
  sim$values, kernel = delay, stop = 32L, indexing = "primary"
)
obs_full <- array(
  rnbinom(length(tri_eventual), mu = as.double(tri_eventual), size = 15),
  dim = dim(tri_eventual)
)
obs_day28 <- cr_table_contributions(obs_full, stop = 28L)
```

## Joint \\R_t\\ filtering and reporting-triangle nowcasting

Passing `obs_day28` with `obs_type = "triangle"` filters the latent
multi-location \\R\_{k,t}\\ trajectories and draws posterior predictive
completions for every unreported cell (\\s + l \> 28\\):

``` r

fit <- cr_smc(
  observations = obs_day28,
  gi = gi,
  delay = delay,
  obs_type = "triangle",
  n_particles = 400L,
  mixing = mix,
  population = pop,
  sigma_global = 0.03,
  sigma_local = 0.08,
  r0 = c(1.4, 1.2),
  history = seed,
  nowcast_draws = 150L
)
```

Click to expand for plot code

``` r

rt_df <- as.data.frame(fit, variable = "rt") |>
  filter(stratum == 1L) |>
  mutate(truth = rt_true[1, time])

nc_df <- as.data.frame(fit, variable = "nowcast") |>
  filter(stratum == 1L) |>
  mutate(
    eventual = colSums(obs_full[1, , ]),
    truncated = colSums(obs_day28[1, , ])
  )

p_rt <- ggplot(rt_df, aes(x = time)) +
  geom_ribbon(
    aes(ymin = q5, ymax = q95, fill = "Posterior (90% CrI)"),
    alpha = 0.2
  ) +
  geom_line(
    aes(y = q50, colour = "Posterior (90% CrI)"),
    linewidth = 0.9
  ) +
  geom_line(
    aes(y = truth, colour = "True R_t"),
    linewidth = 0.9, linetype = "dashed"
  ) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey55") +
  scale_colour_manual(
    values = c("Posterior (90% CrI)" = "#1b6ca8", "True R_t" = "#d95f02"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("Posterior (90% CrI)" = "#1b6ca8"),
    guide = "none"
  ) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(title = "Location 1: R_t", x = "Day", y = expression(R[t])) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

p_nc <- ggplot(nc_df, aes(x = time)) +
  geom_ribbon(
    aes(ymin = q5, ymax = q95, fill = "Nowcast (90% CrI)"),
    alpha = 0.2
  ) +
  geom_line(
    aes(y = q50, colour = "Nowcast (90% CrI)"),
    linewidth = 0.9
  ) +
  geom_point(aes(y = eventual, colour = "Eventual"), shape = 16, size = 1.7) +
  geom_point(aes(y = truncated, colour = "Truncated"), shape = 1, size = 1.7) +
  scale_colour_manual(
    values = c(
      "Nowcast (90% CrI)" = "#1b6ca8",
      "Eventual" = "#2a9d8f",
      "Truncated" = "#d95f02"
    ),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("Nowcast (90% CrI)" = "#1b6ca8"),
    guide = "none"
  ) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(title = "Location 1: nowcast", x = "Onset day", y = "Cases by onset") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p_rt, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_nc, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
```

![Posterior Rt estimates and right-truncated nowcast in Location
1.](realtime-smc_files/figure-html/fit-smc-1.png)

## Online updating as new case reports arrive

For aggregated daily case streams (`obs_type = "cases"`),
[`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md)
and
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md)
store the terminal particle ensemble (`final_state`, `final_log_rt`, and
`final_delay_tail`). When new daily reports arrive,
[`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md)
steps the existing particles forward without refitting the full
historical series, and trailing `NA` columns produce multi-step
forecasts:

``` r

cases_daily <- matrix(
  rnbinom(
    length(sim$values),
    mu = as.double(cr_convolve(sim$values, kernel = delay, history = seed)),
    size = 15
  ),
  nrow = 2
)

fit_day20 <- cr_smc(
  observations = cases_daily[, 1:20],
  gi = gi,
  delay = delay,
  obs_type = "cases",
  n_particles = 300L,
  mixing = mix,
  population = pop,
  sigma_local = 0.08,
  r0 = c(1.4, 1.2),
  history = seed
)

# Advance across days 21..28 plus a 3-day forecast horizon (NA columns)
new_chunk <- cbind(cases_daily[, 21:28], matrix(NA_real_, nrow = 2, ncol = 3))
fit_online <- cr_update(fit_day20, new_chunk)
```

Click to expand for plot code

``` r

on_df <- as.data.frame(fit_online, variable = "expected_reports") |>
  filter(stratum == 1L) |>
  mutate(phase = ifelse(time <= 28L, "Filtered (90% CrI)", "3-day forecast"))

obs_pts <- data.frame(
  time = days,
  cases = cases_daily[1, ],
  batch = ifelse(days <= 20L, "Initial cases", "Updated cases")
)

ggplot() +
  geom_ribbon(
    data = filter(on_df, time <= 28L),
    aes(x = time, ymin = q5, ymax = q95, fill = "Filtered (90% CrI)"),
    alpha = 0.2
  ) +
  geom_ribbon(
    data = filter(on_df, time >= 28L),
    aes(x = time, ymin = q5, ymax = q95, fill = "3-day forecast"),
    alpha = 0.25
  ) +
  geom_line(
    data = filter(on_df, time <= 28L),
    aes(x = time, y = q50, colour = "Filtered (90% CrI)"),
    linewidth = 0.9
  ) +
  geom_line(
    data = filter(on_df, time >= 28L),
    aes(x = time, y = q50, colour = "3-day forecast"),
    linewidth = 0.9, linetype = "dashed"
  ) +
  geom_point(
    data = obs_pts,
    aes(x = time, y = cases, colour = batch),
    size = 1.7
  ) +
  geom_vline(xintercept = c(20, 28), linetype = "dotted", colour = "grey55") +
  scale_colour_manual(
    values = c(
      "Initial cases" = "grey30",
      "Updated cases" = "#d95f02",
      "Filtered (90% CrI)" = "#1b6ca8",
      "3-day forecast" = "#2a9d8f"
    ),
    name = NULL
  ) +
  scale_fill_manual(
    values = c(
      "Filtered (90% CrI)" = "#1b6ca8",
      "3-day forecast" = "#2a9d8f"
    ),
    guide = "none"
  ) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(
    title = "Location 1: online update and 3-day forecast",
    x = "Day",
    y = "Expected daily reports"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Online expected case reports and 3-day forecast in Location
1.](realtime-smc_files/figure-html/online-update-1.png)

### Animated real-time Negative Binomial nowcasting

Evaluating
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md)
across arriving reporting horizons jointly recovers overdispersion,
latent \\R_t\\, and right-truncated case nowcasts from daily reporting
triangles (`data-raw/make-realtime-gif.R`):

![Animated sequence of real-time Negative Binomial SMC2 nowcasts and Rt
estimates across reporting
horizons.](../reference/figures/realtime-smc2.gif)

## Estimating innovation scales and dispersion with SMC2

When the innovation scales, AR(\\p\\) coefficients, day-of-week effects,
or overdispersion \\\theta = (\sigma\_{\text{global}},
\sigma\_{\text{local}}, \phi\_{1..p}, \text{dispersion})\\ are unknown,
[`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md)
runs an outer particle filter over \\\theta\\. It performs blocked PMMH
rejuvenation sweeps using empirical weighted-covariance random-walk
(`"rw_cov"`), Chopin independent Gaussian (`"independent"`), or diagonal
(`"rw_diag"`) proposals. Following Chopin, Jacob, and Papaspiliopoulos
(2013), the filter monitors rejuvenation acceptance at each sweep. When
acceptance falls below `min_accept_rate` (default `0.2`), the inner
particle count doubles up to `max_particles` (default
`4L * n_particles`) using an exchange reweighting step before extra
rejuvenation sweeps.

``` r

p_lo <- c(0.00, 0.02, 0.90, 2.0)
p_hi <- c(0.08, 0.18, 1.00, 50.0)
fit2 <- cr_smc2(
  observations = obs_day28,
  gi = gi,
  delay = delay,
  obs_type = "triangle",
  n_particles = 120L,
  max_particles = 240L,
  min_accept_rate = 0.2,
  n_param_particles = 24L,
  n_rejuvenate = 1L,
  prior_lower = p_lo,
  prior_upper = p_hi,
  mixing = mix,
  population = pop,
  r0 = c(1.4, 1.2),
  history = seed,
  nowcast_draws = 60L
)
```

Click to expand for plot code

``` r

p_names <- c("sigma[global]", "sigma[local]", "phi", "dispersion")
theta_df <- lapply(1:4, function(k) {
  return(data.frame(
    parameter = factor(p_names[k], levels = p_names),
    value = fit2$theta_draws[k, ],
    lo = p_lo[k],
    hi = p_hi[k]
  ))
}) |>
  bind_rows()

theta_sum <- theta_df |>
  group_by(parameter) |>
  summarise(
    q5 = quantile(value, 0.05),
    q50 = quantile(value, 0.50),
    q95 = quantile(value, 0.95),
    .groups = "drop"
  )

p_theta <- ggplot(theta_df, aes(x = value)) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 8L, fill = "#1b6ca8", alpha = 0.35, colour = "white"
  ) +
  geom_vline(
    data = theta_sum, aes(xintercept = q50),
    colour = "#1b6ca8", linewidth = 0.9
  ) +
  geom_vline(
    data = theta_sum, aes(xintercept = q5),
    colour = "#d95f02", linetype = "dotted", linewidth = 0.8
  ) +
  geom_vline(
    data = theta_sum, aes(xintercept = q95),
    colour = "#d95f02", linetype = "dotted", linewidth = 0.8
  ) +
  facet_wrap(~parameter, nrow = 1L, scales = "free", labeller = label_parsed) +
  labs(title = "Posterior hyperparameters", x = NULL, y = "Density") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank())

rt2 <- as.data.frame(fit2, variable = "rt") |>
  filter(stratum == 1L) |>
  mutate(truth = rt_true[1, time])

p_rt2 <- ggplot(rt2, aes(x = time)) +
  geom_ribbon(
    aes(ymin = q5, ymax = q95, fill = "SMC2 (90% CrI)"),
    alpha = 0.2
  ) +
  geom_line(
    aes(y = q50, colour = "SMC2 (90% CrI)"),
    linewidth = 0.9
  ) +
  geom_line(
    aes(y = truth, colour = "True R_t"),
    linewidth = 0.9, linetype = "dashed"
  ) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey55") +
  scale_colour_manual(
    values = c("SMC2 (90% CrI)" = "#1b6ca8", "True R_t" = "#d95f02"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("SMC2 (90% CrI)" = "#1b6ca8"),
    guide = "none"
  ) +
  labs(title = "SMC2: Location 1 R_t", x = "Day", y = expression(R[t])) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
print(p_theta, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_rt2, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
```

![Posterior SMC2 distributions for sigma_global, sigma_local, phi,
dispersion, and Location 1
Rt.](realtime-smc_files/figure-html/fit-smc2-1.png)

## Delay chains, AR(\\p\\), day-of-week effects, and case truncation

Pass a list of delay PMFs `delay = list(pre_delay, rep_delay)` to
separate pre-onset and reporting delays. Combine this with
`ar_order = 2L` for AR(\\p\\) dynamics, `truncation = trunc_pmf` for
case nowcasting, and `week_effect = TRUE` for joint day-of-week
estimation:

``` r

pre_delay <- c(0.4, 0.6)
rep_delay <- c(0.3, 0.5, 0.2)
full_delay <- cr_compose_delays(list(pre_delay, rep_delay))
trunc_pmf <- c(0.25, 0.35, 0.25, 0.15)
dow_true <- c(1.2, 1.15, 1.05, 1.0, 1.1, 0.75, 0.75)

exp_chain <- cr_convolve(
  sim$values[1, ],
  kernel = full_delay,
  history = seed[1, ]
) * dow_true[((days - 1L) %% 7L) + 1L]
q_trunc <- vapply(
  rev(days) - 1L,
  function(a) sum(trunc_pmf[seq_len(min(a + 1L, length(trunc_pmf)))]),
  numeric(1L)
)
cases_trunc <- rnbinom(length(days), mu = exp_chain * q_trunc, size = 14)

fit_chain <- cr_smc2(
  observations = cases_trunc,
  gi = gi,
  delay = list(pre_delay, rep_delay),
  n_particles = 64L,
  max_particles = 128L,
  n_param_particles = 16L,
  n_rejuvenate = 1L,
  ar_order = 2L,
  prior_lower = c(0.0, 0.01, 0.80, -0.40, 2.0),
  prior_upper = c(0.06, 0.14, 1.40, 0.10, 40.0),
  proposal = "independent",
  truncation = trunc_pmf,
  week_effect = TRUE,
  week_length = 7L,
  start_dow = 1L,
  r0 = 1.4,
  history = seed[1, ],
  nowcast_draws = 40L
)
summary(fit_chain)$dow
#>    day      mean          sd        q5       q50       q95
#> 1 day1 1.0312860 0.043764063 0.9984630 1.0422270 1.0422270
#> 2 day2 1.0962809 0.024122985 1.0902501 1.0902501 1.1143731
#> 3 day3 0.8924532 0.009431709 0.8853794 0.8948111 0.8948111
#> 4 day4 1.2086249 0.046741282 1.1969396 1.1969396 1.2436808
#> 5 day5 0.9406688 0.002999704 0.9384190 0.9414187 0.9414187
#> 6 day6 1.0011499 0.001772217 1.0007068 1.0007068 1.0024790
#> 7 day7 0.8295364 0.016441009 0.8172057 0.8336467 0.8336467
```
