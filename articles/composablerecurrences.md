# Getting started with composablerecurrences

`composablerecurrences` provides fast discrete-time epidemiological
recurrences, delay convolutions, reporting-triangle nowcasting, and
sequential Monte Carlo (`SMC` and `SMC2`) backed by compiled C and
trimmed Julia via
[`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org).
Because `libcomposablerecurrences` is staged during package
installation,
[`library(composablerecurrences)`](https://seabbs-bot.github.io/composablerecurrences/)
works immediately without a separate Julia installation. This R package
exposes the core C ABI operators and a lightweight C `SMC` and `SMC2`
taster. For custom Julia modifiers and couplings, automatic
differentiation, GPU or Reactant execution, and `Turing.jl` or
[`EpiAware`](https://epiaware.org) integration, use
[`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org)
directly. A companion Python package is available at
[`composablerecurrences-py`](https://seabbs-bot.github.io/composablerecurrences-py/).

In this quick-start guide, we introduce the core ideas behind renewal
and reporting-delay models. We simulate a right-truncated two-stratum
outbreak and fit both a naive partial-count filter and a triangle-aware
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
model. We then compare both fits against the known truth and advance the
trajectory online with
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md).

## Key concepts in real-time outbreak modelling

Real-time infectious disease surveillance combines two sequential
processes:

- transmission across a generation interval (`gi`), where today’s
  infections depend on earlier infections weighted by the time-varying
  reproduction number \\R_t\\;
- delayed observation across a reporting delay (`delay`), where each
  day’s infections appear in surveillance counts over several subsequent
  reporting dates.

When assessing an ongoing outbreak up to day \\T\\, recent onset cohorts
have not yet completed reporting. This creates right truncation. Summing
partially observed reports by onset date makes recent incidence appear
artificially low unless the incomplete reporting triangle is modelled
directly.

For an introduction to delay distributions, right truncation, and
generative nowcasting workflows, see the [Nowcasting and Forecasting
Infectious Disease Dynamics](https://nfidd.github.io/nfidd/) course and
the [`EpiAware` ecosystem](https://epiaware.org). For adaptive
inner-particle scaling in
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md),
see Chopin, Jacob, and Papaspiliopoulos (2013).

## Setup

Load `composablerecurrences` alongside `dplyr`, `ggplot2`, and `tidyr`
for plotting and reshaping outputs.

``` r

library(composablerecurrences)
library(dplyr)
library(ggplot2)
library(tidyr)
```

## Simulating outbreak data

We simulate `28` days of a two-stratum outbreak in which stratum `1`
starts with \\R\_{1,1} = 1.55\\ before declining to `0.85`, while
stratum `2` starts at \\R\_{2,1} = 1.25\\ and eases to `0.95`. Both
strata exchange `8%` of transmission across an assortative mixing matrix
([`cr_mixing_matrix()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mixing_matrix.md)),
and cases are observed over a `5`-day reporting delay (`0` to `4` days).

``` r

set.seed(2026)

gi <- c(0.15, 0.45, 0.25, 0.15)
delay <- c(0.10, 0.30, 0.30, 0.20, 0.10)
n_days <- 28L
mix <- cr_mixing_matrix(2L, mixing = "assortative", epsilon = 0.08)

days <- seq_len(n_days)
rt_true <- rbind(
  1.55 - 0.70 * pmin(pmax((days - 12) / 7, 0), 1),
  1.25 - 0.30 * pmin(pmax((days - 15) / 6, 0), 1)
)
```

Click to expand for simulation details

First,
[`cr_growth()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_growth.md)
generates an initial seed history matching the coupled initial
reproduction numbers. Then
[`cr_recurrence_simple()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_simple.md)
projects latent daily infections,
[`cr_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_contributions.md)
computes expected counts across `(stratum, lag, onset)`, and
[`cr_table_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_table_contributions.md)
applies right-truncation as of day `28`.

``` r

seed_hist <- cr_growth(
  gi = gi,
  r0 = rt_true[, 1],
  coupling = mix,
  initial_infections = 45,
  n_history = length(gi)
)$history

inf_true <- cr_recurrence_simple(
  gi = gi,
  rt = rt_true,
  history = seed_hist,
  coupling = mix
)

full_exp <- cr_contributions(
  inf_true,
  delay,
  stop = n_days + length(delay) - 1L,
  indexing = "primary"
)
full_tri <- array(
  stats::rnbinom(length(full_exp), mu = as.double(full_exp), size = 15),
  dim = dim(full_exp)
)
tri_day28 <- cr_table_contributions(full_tri, stop = n_days)

partial_cases <- apply(tri_day28, c(1L, 3L), sum, na.rm = TRUE)
eventual_cases <- apply(full_tri[, , days, drop = FALSE], c(1L, 3L), sum)
```

We can now inspect the partially observed case counts alongside the
eventual totals across both strata, showing how right truncation
suppresses the most recent `4` days of onset counts.

Click to expand for plot code

``` r

df_cases <- tibble(
  day = rep(days, each = 2L),
  stratum = rep(c("Stratum 1", "Stratum 2"), times = n_days),
  partial = as.double(partial_cases),
  eventual = as.double(eventual_cases)
)

ggplot(df_cases, aes(x = day)) +
  geom_col(aes(y = partial, fill = "Observed by day 28"), alpha = 0.75) +
  geom_line(
    aes(y = eventual, colour = "Eventual total", group = stratum),
    linewidth = 0.8, linetype = "dashed"
  ) +
  facet_wrap(~stratum, scales = "free_y") +
  scale_fill_manual(values = c("Observed by day 28" = "#b8c4d4"), name = NULL) +
  scale_colour_manual(values = c("Eventual total" = "grey15"), name = NULL) +
  labs(
    title = "Right truncation hides recent onset cases at day 28",
    x = "Infection day",
    y = "Cases"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Simulated partial vs eventual case counts and right-truncated
reporting
counts.](composablerecurrences_files/figure-html/plot-data-1.png)

## Fitting models

We compare a naive filter run on the raw partial sums against an `SMC2`
fit on the reporting triangle that accounts for right truncation and
learns the innovation scales.

### Fit a naive model on partial case counts

A naive application passes the incomplete `partial_cases` matrix to
[`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)
as if reporting were complete on day `28`.

``` r

fit_naive <- cr_smc(
  observations = partial_cases,
  gi = gi,
  delay = delay,
  obs_type = "cases",
  n_particles = 120L,
  sigma_global = 0.04,
  sigma_local = 0.08,
  phi = 0.96,
  mixing = mix,
  r0 = c(1.45, 1.25),
  history = seed_hist,
  nowcast_draws = 0L
)
```

### Fit a model accounting for right truncation

When passing `tri_day28` with `obs_type = "triangle"`,
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
evaluates a Negative Binomial likelihood by default over reported cells
`s + l <= T` (set `dispersion` to `0` for Poisson). At the same time it
estimates \\\theta = (\sigma\_{\text{global}}, \sigma\_{\text{local}},
\phi, \text{dispersion})\\, adapts the inner particle count up to
`max_particles` when rejuvenation acceptance drops below
`min_accept_rate`, and draws completed nowcasts.

``` r

fit_tri <- cr_smc2(
  observations = tri_day28,
  gi = gi,
  delay = delay,
  obs_type = "triangle",
  n_particles = 120L,
  max_particles = 240L,
  min_accept_rate = 0.2,
  n_param_particles = 24L,
  n_rejuvenate = 2L,
  prior_lower = c(0.01, 0.01, 0.90, 2.0),
  prior_upper = c(0.08, 0.16, 1.00, 50.0),
  mixing = mix,
  r0 = c(1.45, 1.25),
  history = seed_hist,
  nowcast_draws = 80L
)
summary(fit_tri)$theta
#>      parameter        mean          sd          q5         q50         q95
#> 1 sigma_global  0.03878205 0.020320798  0.02366077  0.02366077  0.06720069
#> 2  sigma_local  0.09086956 0.014279338  0.07890389  0.07890389  0.10999697
#> 3          phi  0.96624907 0.005719812  0.95436214  0.96769813  0.97104772
#> 4   dispersion 17.17861426 1.683010488 15.04396397 18.13094479 18.50176785
```

## Compare the two models against truth

Comparing posterior \\R_t\\ trajectories against the true curve shows
why modelling right truncation matters near the assessment boundary. The
naive filter interprets missing late reports as a sharp drop in
transmission, whereas
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
preserves calibrated uncertainty and follows the true plateau.

Click to expand for plot code

``` r

rt_naive <- as.data.frame(
  fit_naive, variable = "rt", probs = c(0.05, 0.5, 0.95)
) |>
  mutate(model = "Naive (partial cases)")
rt_tri <- as.data.frame(
  fit_tri, variable = "rt", probs = c(0.05, 0.5, 0.95)
) |>
  mutate(model = "Triangle-aware SMC2")

df_rt <- bind_rows(rt_naive, rt_tri) |>
  mutate(
    stratum_lbl = paste("Stratum", stratum),
    true_rt = rt_true[cbind(stratum, time)]
  )

ggplot(df_rt, aes(x = time)) +
  geom_ribbon(aes(ymin = q5, ymax = q95, fill = model), alpha = 0.20) +
  geom_line(aes(y = q50, colour = model), linewidth = 0.9) +
  geom_line(
    aes(y = true_rt, linetype = "True R_t"),
    colour = "grey15", linewidth = 0.8
  ) +
  geom_hline(yintercept = 1.0, linetype = "dotted", colour = "grey60") +
  facet_wrap(~stratum_lbl, scales = "free_y") +
  scale_colour_manual(
    values = c(
      "Naive (partial cases)" = "#d95f02",
      "Triangle-aware SMC2" = "#1b6ca8"
    ),
    name = NULL
  ) +
  scale_fill_manual(
    values = c(
      "Naive (partial cases)" = "#d95f02",
      "Triangle-aware SMC2" = "#1b6ca8"
    ),
    guide = "none"
  ) +
  scale_linetype_manual(values = c("True R_t" = "dashed"), name = NULL) +
  labs(
    title = "Naive partial counts underestimate recent R_t",
    x = "Day",
    y = expression(R[t])
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Comparison of naive partial-case SMC and triangle-aware SMC2 against
true R_t and eventual
counts.](composablerecurrences_files/figure-html/plot-compare-1.png)

When daily case totals are tracked sequentially on completed counts
(`obs_type = "cases"`),
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md)
extends the saved terminal particle state (`final_state`,
`final_log_rt`, and `final_delay_tail`) in \\O(1)\\ per step without
refitting earlier days.

``` r

new_inf <- cr_recurrence_simple(
  gi = gi,
  rt = matrix(c(0.85, 0.85, 0.95, 0.95), nrow = 2L, ncol = 2L),
  history = inf_true,
  coupling = mix
)
new_obs <- matrix(
  stats::rpois(4L, cr_convolve(cbind(inf_true, new_inf), delay)[, 29:30]),
  nrow = 2L
)

fit_day30 <- cr_update(fit_naive, new_obs)
fit_day30$n_times
#> [1] 30
```

## Learning more

- Compose susceptible depletion, waning immunity flows, and behavioural
  feedback in
  [`vignette("modifiers-and-pipelines")`](https://seabbs-bot.github.io/composablerecurrences/articles/modifiers-and-pipelines.md).
- Work directly with delay matrices, adjoints, and right-truncated
  triangles in
  [`vignette("reporting-triangles")`](https://seabbs-bot.github.io/composablerecurrences/articles/reporting-triangles.md).
- Run adaptive online updating and inspect animated
  [`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
  nowcasts in
  [`vignette("realtime-smc")`](https://seabbs-bot.github.io/composablerecurrences/articles/realtime-smc.md).
- Compare compiled speed against pure-R loops in
  [`vignette("benchmarks")`](https://seabbs-bot.github.io/composablerecurrences/articles/benchmarks.md)
  and against Stan/EpiNow2 workflows in
  [`vignette("comparing-with-epinow2")`](https://seabbs-bot.github.io/composablerecurrences/articles/comparing-with-epinow2.md).
- Use
  [`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org)
  in Julia for full flexibility across custom modifiers, couplings,
  automatic differentiation, GPU or Reactant execution, and `Turing.jl`
  or [`EpiAware`](https://epiaware.org) models.
- Use
  [`composablerecurrences-py`](https://seabbs-bot.github.io/composablerecurrences-py/)
  for the companion Python package.
