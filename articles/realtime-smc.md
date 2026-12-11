# Real-time Rt estimation, nowcasting, and SMC2

`composablerecurrences` pairs its batched C particle stepper
([`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md))
with a native C sequential Monte Carlo engine
([`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md),
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md),
and
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md))
for coupled multi-strata \\R\_{k,t}\\ estimation and right-truncated
reporting-triangle nowcasting.

``` r

library(composablerecurrences)
```

## Coupled multi-location dynamics

Across \\S\\ strata,
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)
models latent log reproduction numbers with shared global shocks
\\\eta_t\\ and local stratum innovations \\\varepsilon\_{k,t}\\:

\\ \log R\_{k,t} = (1 - \phi) \log R\_{k,0} + \phi \log R\_{k,t-1} +
\eta_t + \varepsilon\_{k,t}, \\

with \\\eta_t \sim \mathcal{N}(0, \sigma\_{\text{global}}^2)\\ and
\\\varepsilon\_{k,t} \sim \mathcal{N}(0, \sigma\_{\text{local}}^2)\\.
Observations can be aggregated daily case counts (`obs_type = "cases"`,
with `NA` allowed on missing or forecast days) or a right-truncated
onset-by-delay reporting triangle (`obs_type = "triangle"`). Both
observation modes support a Poisson (`dispersion = 0`) or Negative
Binomial (`dispersion > 0`) likelihood.

Let us simulate a 28-day outbreak across two coupled locations observed
via a right-truncated 5-lag reporting triangle on day 28.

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

# Full eventual triangle vs triangle observed at day 28
tri_eventual <- cr_contributions(
  sim$values, kernel = delay, stop = 32L, indexing = "primary"
)
obs_full <- array(
  rpois(length(tri_eventual), as.double(tri_eventual)),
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

rt_df <- subset(as.data.frame(fit, variable = "rt"), stratum == 1)
nc_df <- subset(as.data.frame(fit, variable = "nowcast"), stratum == 1)
obs_by_onset <- colSums(obs_day28[1, , ])
eventual_by_onset <- colSums(obs_full[1, , ])

old_par <- par(mfrow = c(1, 2), mar = c(4, 3.8, 1.8, 0.8))
plot(
  days, rt_df$q50, type = "l", lwd = 2, col = "#1b6ca8",
  ylim = c(0.6, 1.9), xlab = "Day", ylab = expression(R[t]),
  main = "Location 1: R_t"
)
polygon(
  c(days, rev(days)), c(rt_df$q5, rev(rt_df$q95)),
  col = adjustcolor("#1b6ca8", alpha.f = 0.2), border = NA
)
lines(days, rt_true[1, ], lwd = 2, lty = 2, col = "#d95f02")
abline(h = 1, lty = 3, col = "grey50")

plot(
  days, nc_df$q50, type = "l", lwd = 2, col = "#1b6ca8",
  ylim = c(0, max(nc_df$q95, eventual_by_onset) * 1.05),
  xlab = "Onset day", ylab = "Cases by onset",
  main = "Location 1: nowcast"
)
polygon(
  c(days, rev(days)), c(nc_df$q5, rev(nc_df$q95)),
  col = adjustcolor("#1b6ca8", alpha.f = 0.2), border = NA
)
points(days, eventual_by_onset, pch = 16, cex = 0.8, col = "#2a9d8f")
points(days, obs_by_onset, pch = 1, cex = 0.8, col = "#d95f02")
legend(
  "topleft",
  c("Nowcast (90% CrI)", "Eventual", "Truncated at day 28"),
  col = c("#1b6ca8", "#2a9d8f", "#d95f02"),
  lty = c(1, NA, NA), pch = c(NA, 16, 1), lwd = c(2, NA, NA),
  bty = "n", cex = 0.78
)
```

![Posterior Rt estimates and right-truncated nowcast in Location
1.](realtime-smc_files/figure-html/fit-smc-1.png)

``` r

par(old_par)
```

## Online updating as new case reports arrive

For aggregated daily case streams (`obs_type = "cases"`),
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)
stores the terminal particle ensemble (`final_state`, `final_log_rt`,
and `final_delay_tail`). When new daily reports arrive,
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md)
steps the existing particles forward without refitting the full
historical series, and trailing `NA` columns produce multi-step
forecasts:

``` r

cases_daily <- matrix(
  rpois(
    length(sim$values),
    as.double(cr_convolve(sim$values, kernel = delay, history = seed))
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
on_df <- subset(
  as.data.frame(fit_online, variable = "expected_reports"),
  stratum == 1
)
fc <- on_df$time > 28

plot(
  on_df$time, on_df$q50, type = "n",
  ylim = c(0, max(on_df$q95, cases_daily[1, ]) * 1.08),
  xlab = "Day", ylab = "Expected daily reports",
  main = "Location 1: online update and 3-day forecast"
)
polygon(
  c(on_df$time[!fc], rev(on_df$time[!fc])),
  c(on_df$q5[!fc], rev(on_df$q95[!fc])),
  col = adjustcolor("#1b6ca8", alpha.f = 0.2), border = NA
)
polygon(
  c(on_df$time[on_df$time >= 28], rev(on_df$time[on_df$time >= 28])),
  c(on_df$q5[on_df$time >= 28], rev(on_df$q95[on_df$time >= 28])),
  col = adjustcolor("#2a9d8f", alpha.f = 0.25), border = NA
)
lines(on_df$time[on_df$time <= 20], on_df$q50[on_df$time <= 20],
      lwd = 2, col = "#1b6ca8")
lines(
  on_df$time[on_df$time >= 20 & !fc],
  on_df$q50[on_df$time >= 20 & !fc],
  lwd = 2, col = "#1b6ca8"
)
lines(
  on_df$time[on_df$time >= 28],
  on_df$q50[on_df$time >= 28],
  lwd = 2, lty = 2, col = "#2a9d8f"
)
points(1:20, cases_daily[1, 1:20], pch = 16, cex = 0.75, col = "grey30")
points(21:28, cases_daily[1, 21:28], pch = 16, cex = 0.85, col = "#d95f02")
abline(v = c(20, 28), lty = 3, col = "grey55")
legend(
  "topleft",
  c(
    "Initial cases", "Updated cases",
    "Filtered (90% CrI)", "3-day forecast"
  ),
  col = c("grey30", "#d95f02", "#1b6ca8", "#2a9d8f"),
  pch = c(16, 16, NA, NA), lty = c(NA, NA, 1, 2), lwd = c(NA, NA, 2, 2),
  bty = "n", cex = 0.78
)
```

![Online expected case reports and 3-day forecast in Location
1.](realtime-smc_files/figure-html/online-update-1.png)

## Estimating innovation scales and dispersion with SMC2

When the innovation scales or persistence \\\theta =
(\sigma\_{\text{global}}, \sigma\_{\text{local}}, \phi,
\text{dispersion})\\ are unknown,
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
runs an outer particle filter over \\\theta\\ with particle marginal
Metropolis-Hastings rejuvenation moves alongside the inner state
particles:

``` r

p_lo <- c(0.00, 0.02, 0.90, 0.0)
p_hi <- c(0.08, 0.18, 1.00, 0.0)
fit2 <- cr_smc2(
  observations = obs_day28,
  gi = gi,
  delay = delay,
  obs_type = "triangle",
  n_particles = 120L,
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

rt2 <- subset(as.data.frame(fit2, variable = "rt"), stratum == 1)
p_labs <- c(
  expression(sigma[global]),
  expression(sigma[local]),
  expression(phi)
)

old_par <- par(mfrow = c(2, 2), mar = c(4, 3.8, 2.0, 0.8))
for (k in 1:3) {
  vals <- fit2$theta_draws[k, ]
  qs <- quantile(vals, probs = c(0.05, 0.5, 0.95))
  hist(
    vals, breaks = 8, freq = FALSE,
    col = adjustcolor("#1b6ca8", alpha.f = 0.35),
    border = "white", xlim = c(p_lo[k], p_hi[k]),
    xlab = p_labs[k], ylab = "Density", main = ""
  )
  abline(v = qs, col = c("#d95f02", "#1b6ca8", "#d95f02"),
         lty = c(3, 1, 3), lwd = c(1.5, 2, 1.5))
}
plot(
  days, rt2$q50, type = "l", lwd = 2, col = "#1b6ca8",
  ylim = c(0.6, 1.9), xlab = "Day", ylab = expression(R[t]),
  main = "SMC2: Location 1 R_t"
)
polygon(
  c(days, rev(days)), c(rt2$q5, rev(rt2$q95)),
  col = adjustcolor("#1b6ca8", alpha.f = 0.2), border = NA
)
lines(days, rt_true[1, ], lwd = 2, lty = 2, col = "#d95f02")
abline(h = 1, lty = 3, col = "grey50")
```

![Posterior SMC2 distributions for sigma_global, sigma_local, phi, and
Location 1 Rt.](realtime-smc_files/figure-html/fit-smc2-1.png)

``` r

par(old_par)
```
