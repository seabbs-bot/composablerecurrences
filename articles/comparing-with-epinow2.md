# Comparing composablerecurrences with EpiNow2

Both `composablerecurrences` and
[`EpiNow2`](https://epiforecasts.io/EpiNow2/) estimate time-varying
reproduction numbers \\R_t\\ from delayed epidemiological surveillance
streams using renewal equations. They target different modelling
workflows and inference design goals.

``` r

library(composablerecurrences)
library(dplyr)
library(ggplot2)
```

## Key differences

| Dimension | `composablerecurrences` | `EpiNow2` |
|----|----|----|
| Primary inference | Sequential Monte Carlo ([`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md), [`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)) | Full Bayesian HMC (`NUTS`) or Laplace / Pathfinder via Stan (`CmdStan` / `rstan`) |
| Online updating | Native ([`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md) advances terminal particle state) | Refits full time series when new data arrive |
| Multi-strata & spatial coupling | Built-in [`cr_mixing_matrix()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mixing_matrix.md), gravity coupling, and [`cr_mod_redistribute()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_redistribute.md) | Single series or independent / hierarchical `estimate_infections()` fits |
| Mechanistic modifiers | Composable susceptible depletion, multi-pool vaccination flows, and behavioural feedback | Growth-rate / GP / back-calculation options without finite-pool flows |
| Reporting triangles | Native cohort & report-time triangles ([`cr_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_contributions.md), [`cr_table_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_table_contributions.md)) | Right-truncation via `trunc_opts()` on daily report counts |
| Runtime profile | Sub-second filtering ([`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)) and seconds for [`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md) | Seconds to minutes per Stan model fit |

## Choosing the right tool

- **Use `EpiNow2`** when you want Stan-based Gaussian process \\R_t\\
  smoothing, rich built-in reporting features (day-of-week effects,
  multiple delay distributions with uncertainty, growth rates), and
  standard single-location surveillance pipelines.
- **Use `composablerecurrences`** when you need online step-by-step
  updating via
  [`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md),
  coupled multi-location transmission, mechanistic compartments
  (susceptible depletion, vaccination, waning), or direct
  reporting-triangle modelling at C speed without a Stan toolchain.
- Both tools follow complementary designs inside the broader `EpiAware`
  and `epinowcast` ecosystems.

## Side-by-side workflow

In `EpiNow2`, a typical single-series real-time estimation call looks
like this (not run here because `EpiNow2` is not required):

``` r

library(EpiNow2)

fit_epinow2 <- estimate_infections(
  data = reported_cases,
  generation_time = generation_time_opts(dist = gi_dist),
  delays = delay_opts(dist = delay_dist),
  rt = rt_opts(prior = list(mean = 1.5, sd = 0.5)),
  truncation = trunc_opts(dist = trunc_dist)
)
```

In `composablerecurrences`, you run filtering directly from the numeric
`gi` and `delay` vectors, then advance online when new days arrive:

Click to expand for synthetic series setup

``` r

set.seed(101)
gi <- c(0.15, 0.45, 0.25, 0.15)
delay <- c(0.10, 0.30, 0.30, 0.20, 0.10)
days <- 1:30
rt_true <- 1.5 - 0.65 * pmin(pmax((days - 14) / 7, 0), 1)
seed <- cr_growth(gi = gi, r0 = rt_true[1], initial_infections = 40)$history
inf <- cr_recurrence_simple(gi = gi, rt = rt_true, history = seed)
cases <- rpois(length(inf), cr_convolve(inf, kernel = delay, history = seed))
```

``` r

fit_day24 <- cr_smc(
  observations = cases[1:24],
  gi = gi,
  delay = delay,
  obs_type = "cases",
  n_particles = 350L,
  sigma_local = 0.08,
  r0 = 1.5,
  history = seed
)

fit_day30 <- cr_update(fit_day24, cases[25:30])
```

Click to expand for plot code

``` r

rt_df <- as.data.frame(fit_day30, variable = "rt") |>
  mutate(truth = rt_true[time], panel = "Effective reproduction number")

rep_df <- as.data.frame(fit_day30, variable = "expected_reports") |>
  mutate(observed = cases[time], panel = "Expected daily reports")

ggplot() +
  geom_ribbon(
    data = rt_df, aes(x = time, ymin = q5, ymax = q95),
    fill = "#1b6ca8", alpha = 0.2
  ) +
  geom_line(
    data = rt_df, aes(x = time, y = q50, colour = "Estimate (90% CrI)"),
    linewidth = 0.9
  ) +
  geom_line(
    data = rt_df, aes(x = time, y = truth, colour = "True R_t"),
    linewidth = 0.9, linetype = "dashed"
  ) +
  geom_ribbon(
    data = rep_df, aes(x = time, ymin = q5, ymax = q95),
    fill = "#1b6ca8", alpha = 0.2
  ) +
  geom_line(
    data = rep_df, aes(x = time, y = q50, colour = "Estimate (90% CrI)"),
    linewidth = 0.9
  ) +
  geom_point(
    data = rep_df, aes(x = time, y = observed, colour = "Observed cases"),
    size = 1.6
  ) +
  geom_vline(xintercept = 24, linetype = "dotted", colour = "grey55") +
  facet_wrap(~panel, scales = "free_y", ncol = 1L) +
  scale_colour_manual(
    values = c(
      "Estimate (90% CrI)" = "#1b6ca8",
      "True R_t" = "#d95f02",
      "Observed cases" = "grey30"
    ),
    name = NULL
  ) +
  labs(
    title = "Initial cr_smc() to day 24, updated online to day 30",
    x = "Day", y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Filtered Rt and expected case reports from cr_smc and
cr_update.](comparing-with-epinow2_files/figure-html/cr-example-plot-1.png)
