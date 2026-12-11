
<!-- README.md is generated from README.Rmd. Please edit that file -->

# composablerecurrences <a href="https://seabbs-bot.github.io/composablerecurrences/"><img src="man/figures/logo.png" align="right" height="139" alt="composablerecurrences website" /></a>

<!-- badges: start -->

[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/seabbs-bot/composablerecurrences/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/seabbs-bot/composablerecurrences/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/seabbs-bot/composablerecurrences/branch/main/graph/badge.svg)](https://app.codecov.io/gh/seabbs-bot/composablerecurrences)
[![pkgdown](https://github.com/seabbs-bot/composablerecurrences/actions/workflows/pkgdown.yaml/badge.svg?branch=main)](https://seabbs-bot.github.io/composablerecurrences/)
</br>
[![Universe](https://seabbs-bot.r-universe.dev/badges/composablerecurrences)](https://seabbs-bot.r-universe.dev/composablerecurrences)
[![MIT license](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/seabbs-bot/composablerecurrences/blob/main/LICENSE.md)
[![GitHub contributors](https://img.shields.io/github/contributors/seabbs-bot/composablerecurrences)](https://github.com/seabbs-bot/composablerecurrences/graphs/contributors)
<!-- badges: end -->

Composable recurrences, reporting triangles, and real-time sequential Monte Carlo inference in R.

## Why composablerecurrences?

- Many infectious disease models combine discrete-time recurrences, where each step depends on earlier values, with convolutions, where a delay spreads one series into another.
- Instead of writing custom loops for each variant, `composablerecurrences` provides composable operators for multi-strata mixing, susceptible depletion, vaccination and waning flows, and cohort or report-time delays.
- It computes right-truncated reporting triangles and runs C-level sequential Monte Carlo (`cr_smc()` and `cr_smc2()`) for joint multi-location $R_t$ estimation, online updating, and real-time nowcasting.
- All operators call the prebuilt `libcomposablerecurrences` shared library compiled from [`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org).
- The shared library is staged automatically during `R CMD INSTALL`, so no Julia installation or post-install step is needed.

## Installation

Install the development version from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("seabbs-bot/composablerecurrences")
```

Once published on R-universe, binary builds install directly with `install.packages()`:

``` r
install.packages(
  "composablerecurrences",
  repos = c("https://seabbs-bot.r-universe.dev", "https://cloud.r-project.org")
)
```

## Getting started

Consider an outbreak across three towns connected by travel.
Each town has a finite susceptible population, and a share of infections is reported after a delay.
The reproduction number falls linearly across all three towns between days 50 and 56:

$$\begin{aligned}
v_{t,i} &= R_{t,i} \sum_{j=1}^{3} K_{ij} \sum_{l=1}^{L} g_l \, I_{t-l,j}, \\
I_{t,i} &= S_{t-1,i} \big(1 - e^{-v_{t,i} / N_i}\big), \qquad S_{t,i} = S_{t-1,i} \, e^{-v_{t,i} / N_i}, \\
C_{t,i} &= \rho \sum_{l=0}^{L_w - 1} w_l \, I_{t-l,i},
\end{aligned}$$

where $I_{t,i}$ is daily infections in town $i$, $S_{t,i}$ is the remaining susceptible pool starting at $N_i$, and $C_{t,i}$ is expected reports with ascertainment $\rho = 0.4$.
Town A starts with 10 infections per day on each of the six days before day 1, and towns B and C start at zero.

``` r
library(composablerecurrences)

gi <- c(0.05, 0.20, 0.30, 0.25, 0.12, 0.08)
delay <- c(0.00, 0.10, 0.25, 0.30, 0.20, 0.10, 0.05)
pop <- c(60000, 25000, 10000)
dist <- matrix(c(0, 20, 45, 20, 0, 30, 45, 30, 0), nrow = 3)
grav <- ifelse(row(dist) == col(dist), 0, rep(pop, each = 3) / dist^2)
K <- 0.998 * diag(3) + 0.002 * grav / rowSums(grav)

days <- 1:75
seed <- rbind(rep(10, 6), rep(0, 6), rep(0, 6))
rt <- matrix(
  1.8 - pmin(pmax((days - 50) / 6, 0), 1),
  nrow = 3, ncol = 75, byrow = TRUE
)

sim <- cr_recurrence_depletion(
  gi = gi, rt = rt, population = pop, history = seed, coupling = K
)
reports <- cr_convolve(sim$values, kernel = delay, gain = 0.4, history = seed)

old_par <- par(mfrow = c(1, 3), mar = c(3.8, 3.6, 2.0, 0.8))
cols <- c("#1b6ca8", "#d95f02", "#2a9d8f")
towns <- c("Town A", "Town B", "Town C")
for (i in 1:3) {
  plot(
    days, sim$values[i, ], type = "l", lwd = 2, col = cols[1],
    xlab = "Day", ylab = if (i == 1) "Daily count" else "", main = towns[i]
  )
  lines(days, reports[i, ], lwd = 2, lty = 2, col = cols[2])
  abline(v = c(50, 56), lty = 3, col = "grey60")
}
legend(
  "topright", legend = c("Infections", "Reports"),
  col = cols[1:2], lty = c(1, 2), lwd = 2, bty = "n", cex = 0.85
)
```

<img src="man/figures/README-three-towns-1.png" alt="Daily infections and delayed reports across three coupled towns with an intervention between days 50 and 56." width="100%" />

``` r
par(old_par)
```

Given right-truncated reporting-triangle observations up to an assessment day, `cr_smc()` jointly filters latent $R_{t,i}$ and nowcasts unreported delayed cases:

``` r
set.seed(42)
exp_full <- cr_contributions(
  sim$values[, 1:40],
  kernel = delay,
  gain = 0.4,
  history = seed,
  stop = 46L,
  indexing = "primary"
)
obs_full <- array(
  rpois(length(exp_full), as.double(exp_full)),
  dim = dim(exp_full)
)
obs_tri <- cr_table_contributions(obs_full, stop = 40L)

fit <- cr_smc(
  observations = obs_tri,
  gi = gi,
  delay = delay,
  obs_type = "triangle",
  n_particles = 300L,
  mixing = K,
  population = pop,
  ascertainment = 0.4,
  sigma_local = 0.08,
  r0 = c(1.8, 1.8, 1.8),
  history = seed,
  nowcast_draws = 80L
)

d40 <- 1:40
rt_a <- subset(as.data.frame(fit, variable = "rt"), stratum == 1)
nc_a <- subset(as.data.frame(fit, variable = "nowcast"), stratum == 1)
obs_a <- colSums(obs_tri[1, , ])
ev_a <- colSums(exp_full[1, , ])

old_par <- par(mfrow = c(1, 2), mar = c(3.8, 3.8, 2.0, 0.8))
plot(
  d40, rt_a$q50, type = "l", lwd = 2, col = cols[1],
  ylim = c(0.8, 2.2), xlab = "Day", ylab = expression(R[t]),
  main = "Town A: filtered R_t"
)
polygon(
  c(d40, rev(d40)), c(rt_a$q5, rev(rt_a$q95)),
  col = adjustcolor(cols[1], alpha.f = 0.2), border = NA
)
lines(d40, rt[1, d40], lwd = 2, lty = 2, col = cols[2])
legend(
  "bottomleft", c("Posterior (90% CrI)", "True R_t"),
  col = cols[1:2], lty = c(1, 2), lwd = 2, bty = "n", cex = 0.85
)

plot(
  d40, nc_a$q50, type = "l", lwd = 2, col = cols[1],
  ylim = c(0, max(nc_a$q95, ev_a) * 1.05),
  xlab = "Onset day", ylab = "Cases by onset",
  main = "Town A: day-40 nowcast"
)
polygon(
  c(d40, rev(d40)), c(nc_a$q5, rev(nc_a$q95)),
  col = adjustcolor(cols[1], alpha.f = 0.2), border = NA
)
lines(d40, ev_a, lwd = 2, col = cols[3])
points(d40, obs_a, pch = 1, cex = 0.75, col = cols[2])
legend(
  "topleft", c("Nowcast (90% CrI)", "Expected", "Truncated"),
  col = c(cols[1], cols[3], cols[2]),
  lty = c(1, 1, NA), pch = c(NA, NA, 1), lwd = c(2, 2, NA),
  bty = "n", cex = 0.85
)
```

<img src="man/figures/README-smc-preview-1.png" alt="Posterior Town A reproduction number and right-truncated nowcast at day 40." width="100%" />

``` r
par(old_par)
```

## Where to learn more

- `vignette("composablerecurrences")` builds the three-town model step by step from a single renewal series to spatial coupling, depletion, and state resumption.
- `vignette("modifiers-and-pipelines")` adds multi-pool vaccination, waning immunity, behavioural feedback, and post-draw movement modifiers.
- `vignette("reporting-triangles")` covers onset-by-delay reporting triangles, right truncation, cohort-varying delays, and transposed convolutions.
- `vignette("realtime-smc")` demonstrates multi-location $R_t$ filtering, right-truncated reporting-triangle nowcasting, online updates with `cr_update()`, and hyperparameter estimation with `cr_smc2()`.

## Contributing

Contributions and issue reports are welcome via [GitHub Issues](https://github.com/seabbs-bot/composablerecurrences/issues) following the [epinowcast contributing guide](https://github.com/epinowcast/.github/blob/main/CONTRIBUTING.md) and [code of conduct](https://github.com/epinowcast/.github/blob/main/CODE_OF_CONDUCT.md).
