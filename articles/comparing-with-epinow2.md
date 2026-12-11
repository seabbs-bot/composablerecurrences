# Comparing composablerecurrences with EpiNow2

Both `composablerecurrences` and
[`EpiNow2`](https://epiforecasts.io/EpiNow2/) estimate time-varying
reproduction numbers \\R_t\\ from delayed surveillance streams using
renewal equations. They target different modelling workflows and
inference design goals.

``` r

library(composablerecurrences)
library(dplyr)
library(ggplot2)
```

## Key differences

| Dimension | `composablerecurrences` | `EpiNow2` |
|----|----|----|
| Primary inference | Sequential Monte Carlo taster ([`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md), [`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)) | Full Bayesian HMC (`NUTS`) or Laplace / Pathfinder via Stan (`CmdStan` / `rstan`) |
| Online updating | Native ([`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md) advances terminal particle state) | Refits full time series when new data arrive |
| Multi-strata & spatial coupling | Built-in [`cr_mixing_matrix()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mixing_matrix.md), gravity coupling, and [`cr_mod_redistribute()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_redistribute.md) | Single series or independent / hierarchical `estimate_infections()` fits |
| Mechanistic modifiers | Composable susceptible depletion, multi-pool vaccination flows, and behavioural feedback | Growth-rate / GP / back-calculation options without finite-pool flows |
| Reporting triangles | Native cohort & report-time triangles ([`cr_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_contributions.md), [`cr_table_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_table_contributions.md)) | Right-truncation via `trunc_opts()` on daily report counts |
| Runtime profile | Sub-second filtering ([`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)) and \< 1s [`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md) | Seconds to minutes per Stan model fit |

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
- **Use
  [`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org)**
  in Julia when you want full modelling flexibility beyond the R C ABI.
  It supports custom modifiers and couplings, automatic differentiation,
  GPU and Reactant execution, and Bayesian HMC or SMC inference through
  `Turing.jl` and [`EpiAware`](https://epiaware.org).
- **Use
  [`composablerecurrences-py`](https://seabbs-bot.github.io/composablerecurrences-py/)**
  when you want the same compiled C operators from Python.
- Both tools follow complementary designs inside the broader `EpiAware`
  and `epinowcast` ecosystems.

## Side-by-side benchmark and fit

We compare
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md) +
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md),
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md),
and `EpiNow2::estimate_infections()` on a 42-day Negative Binomial
outbreak (`size = 15`) where true \\R_t\\ transitions linearly from
`1.45` down to `0.85` between days 18 and 26. Because `EpiNow2` and
`CmdStan` are optional at vignette build time, the benchmark script
(`data-raw/compare-epinow2.R`) saves precomputed outputs from `EpiNow2`
alongside exact elapsed wall-clock timings.

``` r

# Initial 35-day fit + 7-day online update in composablerecurrences
fit_smc_35 <- cr_smc(
  observations = cases[1:35],
  gi = gi,
  delay = delay,
  obs_type = "cases",
  n_particles = 500L,
  sigma_local = 0.08,
  phi = 0.98,
  r0 = 1.45,
  history = seed,
  nowcast_draws = 0L
)
fit_smc_42 <- cr_update(fit_smc_35, cases[36:42])

# Full joint SMC2 hyperparameter fit (estimating dispersion on [2, 50])
fit_smc2_42 <- cr_smc2(
  observations = cases,
  gi = gi,
  delay = delay,
  obs_type = "cases",
  n_particles = 160L,
  max_particles = 320L,
  n_param_particles = 32L,
  n_rejuvenate = 2L,
  prior_lower = c(0.00, 0.01, 0.88, 2.0),
  prior_upper = c(0.06, 0.16, 1.00, 50.0),
  r0 = 1.45,
  history = seed,
  nowcast_draws = 0L
)

# Matching Negative Binomial model in EpiNow2 (CmdStan HMC, 4 chains)
library(EpiNow2)
fit_en_42 <- estimate_infections(
  data = data.frame(date = dates, confirm = as.integer(cases)),
  generation_time = generation_time_opts(
    dist = NonParametric(pmf = c(0, gi))
  ),
  delays = delay_opts(dist = NonParametric(pmf = delay)),
  rt = rt_opts(prior = LogNormal(mean = 1.45, sd = 0.3)),
  obs = obs_opts(family = "negbin", week_effect = FALSE),
  stan = stan_opts(
    samples = 1000L,
    warmup = 250L,
    chains = 4L,
    cores = 4L,
    backend = "cmdstanr"
  ),
  forecast = forecast_opts(horizon = 0L)
)
```

### Wall-clock runtime

Measured on aarch64-apple-darwin23 / aarch64 using `EpiNow2` 1.8.0.9000
and `CmdStan` 2.40.0 (`1,000` post-warmup HMC draws across `4` parallel
chains):

| Method | Initial 35 days | Add days 36 to 42 | Total 42-day wall time |
|:---|---:|---:|---:|
| cr_smc() + cr_update() | 0.017 s | 0.039 s | 0.056 s |
| cr_smc2() | \- | \- | 0.560 s |
| EpiNow2::estimate_infections() (4 chains, CmdStan) | 16.862 s | 2.962 s | 2.962 s |

Updating an active
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)
filter with 7 new daily counts takes 39 ms without re-evaluating days 1
to 35, whereas
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
fits all 42 days and jointly estimates overdispersion (median 17.0 vs
true 15.0) in 0.56 s. Once compiled, refitting `EpiNow2` across all 42
days takes 2.96 s (16.86 s including first-call Stan compilation).

### Posterior \\R_t\\ and reported cases

Click to expand for plot code

``` r

methods_ord <- c(
  "cr_smc() + cr_update()",
  "cr_smc2()",
  "EpiNow2 (HMC)"
)
rt_plot <- cmp$rt_df |>
  mutate(
    method = factor(method, levels = methods_ord),
    panel = "Effective reproduction number R_t"
  )
cases_plot <- cmp$cases_df |>
  mutate(
    method = factor(method, levels = methods_ord),
    panel = "Expected daily case reports"
  )
truth_rt <- cmp$obs_df |>
  mutate(panel = "Effective reproduction number R_t")
truth_cases <- cmp$obs_df |>
  mutate(panel = "Expected daily case reports")

cols <- c(
  "cr_smc() + cr_update()" = "#1b6ca8",
  "cr_smc2()" = "#2a9d8f",
  "EpiNow2 (HMC)" = "#7b2cbf"
)

p_rt <- ggplot(rt_plot, aes(x = time)) +
  geom_ribbon(aes(ymin = q5, ymax = q95, fill = method), alpha = 0.16) +
  geom_line(aes(y = q50, colour = method), linewidth = 0.85) +
  geom_line(
    data = truth_rt,
    aes(x = time, y = rt_true, linetype = "True R_t"),
    colour = "grey15",
    linewidth = 0.85
  ) +
  geom_vline(xintercept = 35, linetype = "dotted", colour = "grey55") +
  facet_wrap(~method, nrow = 1L) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_fill_manual(values = cols, guide = "none") +
  scale_linetype_manual(values = c("True R_t" = "dashed"), name = NULL) +
  labs(
    title = "Posterior R_t (90% CrI) across methods",
    x = NULL,
    y = expression(R[t])
  ) +
  theme_minimal(base_size = 10.5) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

p_cases <- ggplot(cases_plot, aes(x = time)) +
  geom_point(
    data = truth_cases,
    aes(x = time, y = cases, shape = "Observed cases"),
    colour = "grey35",
    size = 1.2
  ) +
  geom_ribbon(aes(ymin = q5, ymax = q95, fill = method), alpha = 0.16) +
  geom_line(aes(y = q50, colour = method), linewidth = 0.85) +
  geom_vline(xintercept = 35, linetype = "dotted", colour = "grey55") +
  facet_wrap(~method, nrow = 1L) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_fill_manual(values = cols, guide = "none") +
  scale_shape_manual(values = c("Observed cases" = 16L), name = NULL) +
  labs(
    title = "Expected daily reports (90% CrI)",
    x = "Day",
    y = "Daily cases"
  ) +
  theme_minimal(base_size = 10.5) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
print(p_rt, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_cases, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
```

![Comparison of posterior Rt and expected daily cases from cr_smc plus
cr_update, cr_smc2, and EpiNow2 against true simulated
values.](comparing-with-epinow2_files/figure-html/epinow2-plot-1.png)

Both
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)
/
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
and `EpiNow2` recover the trajectory from `1.45` to `0.85` and fit daily
case reports closely. `EpiNow2` yields a smooth Gaussian process curve
across the transition, whereas the state-space random walk in
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)
/
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
tracks sharper step changes with wider particle uncertainty and fast
incremental updates. If you need custom Julia modifiers or couplings,
automatic differentiation, GPU or Reactant execution, or `Turing.jl` HMC
inference inside [`EpiAware`](https://epiaware.org), use
[`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org)
directly. Python users can access the same compiled C operators via
[`composablerecurrences-py`](https://seabbs-bot.github.io/composablerecurrences-py/).
