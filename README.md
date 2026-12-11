
<!-- README.md is generated from README.Rmd. Please edit that file -->

# composablerecurrences <a href="https://seabbs-bot.github.io/composablerecurrences/"><img src="man/figures/logo.png" align="right" height="139" alt="composablerecurrences website" /></a>

<!-- badges: start -->

[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/seabbs-bot/composablerecurrences/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/seabbs-bot/composablerecurrences/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/seabbs-bot/composablerecurrences/branch/main/graph/badge.svg)](https://app.codecov.io/gh/seabbs-bot/composablerecurrences)
[![pkgdown](https://github.com/seabbs-bot/composablerecurrences/actions/workflows/pkgdown.yaml/badge.svg?branch=main)](https://seabbs-bot.github.io/composablerecurrences/)
<br />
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
- Use [`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org) directly in Julia for full flexibility, including custom modifiers and couplings, automatic differentiation, GPU and Reactant execution, and `Turing.jl` or [`EpiAware`](https://epiaware.org) integration.
- A companion Python package is available at [`composablerecurrences-py`](https://seabbs-bot.github.io/composablerecurrences-py/).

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
  repos = c(
    "https://seabbs-bot.r-universe.dev",
    "https://cloud.r-project.org"
  )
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

<details>

<summary>

Click to expand for spatial coupling and parameter setup
</summary>

``` r
library(composablerecurrences)
library(dplyr)
library(ggplot2)
library(tidyr)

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
```

</details>

``` r
sim <- cr_recurrence_depletion(
  gi = gi, rt = rt, population = pop, history = seed, coupling = K
)
reports <- cr_convolve(sim$values, kernel = delay, gain = 0.4, history = seed)
```

<details>

<summary>

Click to expand for plot code
</summary>

``` r
towns <- c("Town A", "Town B", "Town C")
df_sim <- expand.grid(town = towns, day = days) |>
  mutate(
    Infections = as.vector(sim$values),
    Reports = as.vector(reports)
  ) |>
  pivot_longer(
    c("Infections", "Reports"),
    names_to = "series",
    values_to = "count"
  )

ggplot(df_sim, aes(x = day, y = count, colour = series, linetype = series)) +
  geom_line(linewidth = 0.85) +
  geom_vline(xintercept = c(50, 56), linetype = "dotted", colour = "grey55") +
  facet_wrap(~town, scales = "free_y") +
  scale_colour_manual(
    values = c("Infections" = "#1b6ca8", "Reports" = "#d95f02"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("Infections" = "solid", "Reports" = "dashed"),
    name = NULL
  ) +
  labs(x = "Day", y = "Daily count") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

</details>

<img src="man/figures/README-three-towns-1.png" alt="Daily infections and delayed reports across three coupled towns with an intervention between days 50 and 56." width="100%" />

Given right-truncated reporting-triangle observations up to an assessment day, `cr_smc()` jointly filters latent $R_{t,i}$ and nowcasts unreported delayed cases:

<details>

<summary>

Click to expand for reporting-triangle simulation
</summary>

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
  rnbinom(length(exp_full), mu = as.double(exp_full), size = 15),
  dim = dim(exp_full)
)
obs_tri <- cr_table_contributions(obs_full, stop = 40L)
```

</details>

``` r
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
```

<details>

<summary>

Click to expand for plot code
</summary>

``` r
rt_a <- as.data.frame(fit, variable = "rt") |>
  filter(stratum == 1L) |>
  mutate(panel = "Town A: filtered R_t", truth = rt[1, time])

nc_a <- as.data.frame(fit, variable = "nowcast") |>
  filter(stratum == 1L) |>
  mutate(
    panel = "Town A: day-40 nowcast",
    expected = colSums(exp_full[1, , ]),
    truncated = colSums(obs_tri[1, , ])
  )

p_rt <- ggplot(rt_a, aes(x = time)) +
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
  scale_colour_manual(
    values = c("Posterior (90% CrI)" = "#1b6ca8", "True R_t" = "#d95f02"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("Posterior (90% CrI)" = "#1b6ca8"),
    guide = "none"
  ) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(title = "Town A: filtered R_t", x = "Day", y = expression(R[t])) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

p_nc <- ggplot(nc_a, aes(x = time)) +
  geom_ribbon(
    aes(ymin = q5, ymax = q95, fill = "Nowcast (90% CrI)"),
    alpha = 0.2
  ) +
  geom_line(
    aes(y = q50, colour = "Nowcast (90% CrI)"),
    linewidth = 0.9
  ) +
  geom_line(aes(y = expected, colour = "Expected"), linewidth = 0.85) +
  geom_point(aes(y = truncated, colour = "Truncated"), shape = 1, size = 1.6) +
  scale_colour_manual(
    values = c(
      "Nowcast (90% CrI)" = "#1b6ca8",
      "Expected" = "#2a9d8f",
      "Truncated" = "#d95f02"
    ),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("Nowcast (90% CrI)" = "#1b6ca8"),
    guide = "none"
  ) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(
    title = "Town A: day-40 nowcast",
    x = "Onset day", y = "Cases by onset"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p_rt, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_nc, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
```

</details>

<img src="man/figures/README-smc-preview-1.png" alt="Posterior Town A reproduction number and right-truncated nowcast at day 40." width="100%" />

## Real-time nowcasting and SMC2 taster

The package includes a lightweight C-level sequential Monte Carlo taster (`cr_smc()`, `cr_smc2()`, and `cr_update()`) built directly on its recurrence and reporting-triangle operators.
It uses Negative Binomial observations by default (`dispersion = 0` selects Poisson) and updates both latent $R_t$ and right-truncated case nowcasts as new reporting horizons arrive:

![Real-time Negative Binomial SMC2 nowcasts and Rt estimates across reporting horizons](man/figures/realtime-smc2.gif)

## Where to learn more

- `vignette("composablerecurrences")` compares naive partial-case filtering against right-truncated `cr_smc2()` nowcasting and `cr_update()`.
- `vignette("modifiers-and-pipelines")` adds multi-pool vaccination, waning immunity, behavioural feedback, and post-draw movement modifiers.
- `vignette("reporting-triangles")` covers onset-by-delay reporting triangles, right truncation, cohort-varying delays, and transposed convolutions.
- `vignette("realtime-smc")` demonstrates multi-location $R_t$ filtering, right-truncated reporting-triangle nowcasting, online updates with `cr_update()`, and hyperparameter estimation with `cr_smc2()`.
- `vignette("benchmarks")` benchmarks `composablerecurrences` operators against pure R and `stats::convolve()`.
- `vignette("comparing-with-epinow2")` compares `composablerecurrences` with `EpiNow2`.
- See [`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org) for custom Julia modifiers and couplings, automatic differentiation, GPU and Reactant backends, and `Turing.jl` or [`EpiAware`](https://epiaware.org) integration.
- See [`composablerecurrences-py`](https://seabbs-bot.github.io/composablerecurrences-py/) for the companion Python interface.

## Contributing

Contributions and issue reports are welcome via [GitHub Issues](https://github.com/seabbs-bot/composablerecurrences/issues) following the [epinowcast contributing guide](https://github.com/epinowcast/.github/blob/main/CONTRIBUTING.md) and [code of conduct](https://github.com/epinowcast/.github/blob/main/CODE_OF_CONDUCT.md).
