# Getting started: three towns, step by step

This guide builds the three-town outbreak model on the package home page
one piece at a time:

1.  a renewal process in one town;
2.  a reporting delay and weekly aggregation;
3.  three towns coupled by gravity travel;
4.  susceptible depletion, an intervention, and state resumption.

All recurrence and convolution operators execute in compiled C and
trimmed Julia code via `libcomposablerecurrences`, which is bundled
during installation.

``` r

library(composablerecurrences)
library(dplyr)
library(ggplot2)
library(tidyr)
```

## One town

In a discrete-time renewal process, daily infections \\I_t\\ are a
weighted sum of earlier infections scaled by the reproduction number
\\R_t\\:

\\ I_t = R_t \sum\_{l=1}^{L} g_l \\ I\_{t-l}, \\

where \\g_l\\ is the generation-interval weight on lag \\l \ge 1\\.
Infections before day 1 form the `history` vector.
[`cr_growth()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_growth.md)
solves the Euler-Lotka growth rate for an initial reproduction number
and can generate an exponential seed history, or you can pass a fixed
vector directly.

``` r

gi <- c(0.05, 0.20, 0.30, 0.25, 0.12, 0.08)
n_days <- 75L
one_seed <- rep(10, length(gi))

growth <- cr_growth(gi = gi, r0 = 1.8)
one_town <- cr_recurrence_simple(
  gi = gi,
  rt = rep(1.8, n_days),
  history = one_seed
)
```

Click to expand for plot code

``` r

df_one <- data.frame(day = seq_len(n_days), infections = one_town)

ggplot(df_one, aes(x = day, y = infections)) +
  geom_line(colour = "#1b6ca8", linewidth = 0.9) +
  labs(
    title = sprintf(
      "Exponential growth rate: %.1f%% per day",
      100 * growth$rate
    ),
    x = "Day",
    y = "Infections"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())
```

![Exponential growth of daily infections in a single
town.](composablerecurrences_files/figure-html/one-town-1.png)

Infections grow exponentially at roughly 18% per day.

## A reporting delay and weekly totals

Observed reports \\C_t\\ represent a fraction \\\rho\\ of infections
delayed across \\L_w\\ lags starting at lag 0:

\\ C_t = \rho \sum\_{l=0}^{L_w - 1} w_l \\ I\_{t-l}. \\

Passing the same `history` to
[`cr_convolve()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_convolve.md)
includes pre-day-1 infections in the early reports.
[`cr_window_sums()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_window_sums.md)
aggregates daily reports into consecutive reporting windows such as
weeks.

``` r

delay <- c(0.00, 0.10, 0.25, 0.30, 0.20, 0.10, 0.05)
one_reports <- cr_convolve(
  one_town,
  kernel = delay,
  gain = 0.4,
  history = one_seed
)

week_ends <- seq(7L, 70L, by = 7L)
weekly <- cr_window_sums(one_reports, ends = week_ends)
```

Click to expand for plot code

``` r

df_daily <- data.frame(
  day = seq_len(n_days),
  Infections = one_town,
  Reports = one_reports
) |>
  pivot_longer(
    c("Infections", "Reports"),
    names_to = "series",
    values_to = "count"
  )

p_daily <- ggplot(
  df_daily,
  aes(x = day, y = count, colour = series, linetype = series)
) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c("Infections" = "#1b6ca8", "Reports" = "#d95f02"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("Infections" = "solid", "Reports" = "dashed"),
    name = NULL
  ) +
  labs(title = "Daily counts", x = "Day", y = "Count") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

df_weekly <- data.frame(week = seq_along(weekly), count = weekly)
p_week <- ggplot(df_weekly, aes(x = factor(week), y = count)) +
  geom_col(fill = "#2a9d8f") +
  labs(title = "Weekly window totals", x = "Week", y = "Reported cases") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank())

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p_daily, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_week, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
```

![Daily infections versus delayed reports and weekly total reports in
one town.](composablerecurrences_files/figure-html/one-delay-1.png)

## Three towns with spatial coupling

Across \\S = 3\\ strata, a row-normalised coupling matrix \\K\\ mixes
infectious pressure across towns before multiplying by \\R\_{t,i}\\:

\\ I\_{t,i} = R\_{t,i} \sum\_{j=1}^{3} K\_{ij} \sum\_{l=1}^{L} g_l \\
I\_{t-l,j}, \qquad K\_{ij} = 0.998 \\ \delta\_{ij} + 0.002 \\
\frac{G\_{ij}}{\sum\_{m} G\_{im}}, \\

with gravity weights \\G\_{ij} = N_j / d\_{ij}^2\\ for \\i \neq j\\ and
\\G\_{ii} = 0\\. For uniform off-diagonal or population-weighted mixing
without distances,
[`cr_mixing_matrix()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mixing_matrix.md)
constructs \\K\\ in one call.

Click to expand for gravity coupling setup

``` r

pop <- c(60000, 25000, 10000)
dist <- matrix(c(0, 20, 45, 20, 0, 30, 45, 30, 0), nrow = 3)
grav <- ifelse(row(dist) == col(dist), 0, rep(pop, each = 3) / dist^2)
K <- 0.998 * diag(3) + 0.002 * grav / rowSums(grav)
seed <- rbind(one_seed, rep(0, 6), rep(0, 6))
```

``` r

coupled <- cr_recurrence_simple(
  gi = gi,
  rt = matrix(1.8, nrow = 3, ncol = n_days),
  history = seed,
  coupling = K
)
```

Click to expand for plot code

``` r

towns <- c("Town A", "Town B", "Town C")
df_coupled <- expand.grid(town = towns, day = seq_len(n_days)) |>
  mutate(infections = as.vector(coupled))

ggplot(df_coupled, aes(x = day, y = infections, colour = town)) +
  geom_line(linewidth = 0.9) +
  scale_y_log10() +
  scale_colour_manual(
    values = c(
      "Town A" = "#1b6ca8",
      "Town B" = "#d95f02",
      "Town C" = "#2a9d8f"
    ),
    name = NULL
  ) +
  labs(x = "Day", y = "Infections (log scale)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Log-scale daily infections across three coupled towns seeded only in
Town A.](composablerecurrences_files/figure-html/coupled-1.png)

Towns B and C are seeded by travel from Town A and then grow at the same
rate.

## Susceptible depletion and an intervention

In a finite population \\N_i\\, hazard depletion draws infections from
the remaining susceptible pool \\S\_{t-1,i}\\:

\\ I\_{t,i} = S\_{t-1,i} \big(1 - e^{-v\_{t,i} / N_i}\big), \qquad
S\_{t,i} = S\_{t-1,i} \\ e^{-v\_{t,i} / N_i}, \\

where \\v\_{t,i}\\ is pre-depletion demand. We combine per-town
depletion with a linear drop in \\R\_{t,i}\\ from 1.8 to 0.8 between
days 50 and 56:

``` r

days <- seq_len(n_days)
rt <- matrix(
  1.8 - pmin(pmax((days - 50) / 6, 0), 1),
  nrow = 3, ncol = n_days, byrow = TRUE
)

sim <- cr_recurrence_depletion(
  gi = gi,
  rt = rt,
  population = pop,
  history = seed,
  coupling = K
)
```

Click to expand for plot code

``` r

susceptible_share <- 1 - t(apply(sim$values, 1, cumsum)) / pop
df_full <- expand.grid(town = towns, day = days) |>
  mutate(
    Infections = as.vector(sim$values),
    `Susceptible share` = as.vector(susceptible_share)
  ) |>
  pivot_longer(
    c("Infections", "Susceptible share"),
    names_to = "metric",
    values_to = "value"
  )

ggplot(df_full, aes(x = day, y = value, colour = town)) +
  geom_line(linewidth = 0.9) +
  geom_vline(xintercept = c(50, 56), linetype = "dotted", colour = "grey55") +
  facet_wrap(~metric, scales = "free_y") +
  scale_colour_manual(
    values = c(
      "Town A" = "#1b6ca8",
      "Town B" = "#d95f02",
      "Town C" = "#2a9d8f"
    ),
    name = NULL
  ) +
  labs(x = "Day", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Infections and remaining susceptible share across three towns under
depletion and an
intervention.](composablerecurrences_files/figure-html/full-model-1.png)

Town A peaks around day 36 from susceptible depletion before the
intervention begins. Towns B and C peak at day 50 when the intervention
reduces \\R\_{t,i}\\.

## Pausing and resuming state

[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md)
exposes the general modifier pipeline and can return a flat terminal
`state` vector (`return_state = TRUE`). Passing that `state` to a later
call continues the trajectory without replaying earlier history, which
is how sequential filtering and scenario branching advance step by step.

``` r

mod <- cr_mod_depletion(population = pop, form = "hazard")
part1 <- cr_recurrence(
  kernel = gi,
  gain = rt[, 1:40],
  history = seed,
  coupling = K,
  modifiers = list(mod),
  return_state = TRUE
)
part2 <- cr_recurrence(
  kernel = gi,
  gain = rt,
  state = part1$state,
  coupling = K,
  modifiers = list(mod),
  start = 41L,
  n_times = 35L
)

stopifnot(max(abs(cbind(part1$values, part2$values) - sim$values)) < 1e-10)
```

Click to expand for plot code

``` r

df_resume <- bind_rows(
  data.frame(
    day = days,
    infections = sim$values[1, ],
    segment = "Continuous"
  ),
  data.frame(
    day = 1:40,
    infections = part1$values[1, ],
    segment = "Part 1 (days 1-40)"
  ),
  data.frame(
    day = 41:75,
    infections = part2$values[1, ],
    segment = "Part 2 (days 41-75)"
  )
)

ggplot(
  df_resume,
  aes(x = day, y = infections, colour = segment, linetype = segment)
) +
  geom_line(aes(linewidth = segment)) +
  geom_vline(xintercept = 40, linetype = "dotted", colour = "grey55") +
  scale_colour_manual(
    values = c(
      "Continuous" = "grey75",
      "Part 1 (days 1-40)" = "#1b6ca8",
      "Part 2 (days 41-75)" = "#d95f02"
    ),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c(
      "Continuous" = "solid",
      "Part 1 (days 1-40)" = "solid",
      "Part 2 (days 41-75)" = "dashed"
    ),
    name = NULL
  ) +
  scale_linewidth_manual(
    values = c(
      "Continuous" = 2.0,
      "Part 1 (days 1-40)" = 0.9,
      "Part 2 (days 41-75)" = 0.9
    ),
    guide = "none"
  ) +
  labs(
    title = "Pausing and resuming at day 40",
    x = "Day",
    y = "Town A infections"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Paused and resumed Town A daily infections overlaid on the continuous
simulation.](composablerecurrences_files/figure-html/state-resume-1.png)
