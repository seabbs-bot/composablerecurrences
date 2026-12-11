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

plot(
  seq_len(n_days), one_town, type = "l", lwd = 2, col = "#1b6ca8",
  xlab = "Day", ylab = "Infections",
  main = sprintf("Exponential growth rate: %.1f%% per day", 100 * growth$rate)
)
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

old_par <- par(mfrow = c(1, 2), mar = c(4, 3.8, 1.8, 0.8))
plot(
  seq_len(n_days), one_town, type = "l", lwd = 2, col = "#1b6ca8",
  xlab = "Day", ylab = "Daily count", main = "Infections and reports"
)
lines(seq_len(n_days), one_reports, lwd = 2, lty = 2, col = "#d95f02")
legend(
  "topleft", c("Infections", "Delayed reports"),
  col = c("#1b6ca8", "#d95f02"), lty = c(1, 2), lwd = 2, bty = "n", cex = 0.85
)

barplot(
  weekly, names.arg = seq_along(weekly), col = "#2a9d8f", border = NA,
  xlab = "Week", ylab = "Weekly reported cases", main = "Weekly window totals"
)
```

![Daily infections versus delayed reports and weekly total reports in
one town.](composablerecurrences_files/figure-html/one-delay-1.png)

``` r

par(old_par)
```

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

``` r

pop <- c(60000, 25000, 10000)
dist <- matrix(c(0, 20, 45, 20, 0, 30, 45, 30, 0), nrow = 3)
grav <- ifelse(row(dist) == col(dist), 0, rep(pop, each = 3) / dist^2)
K <- 0.998 * diag(3) + 0.002 * grav / rowSums(grav)

seed <- rbind(one_seed, rep(0, 6), rep(0, 6))
coupled <- cr_recurrence_simple(
  gi = gi,
  rt = matrix(1.8, nrow = 3, ncol = n_days),
  history = seed,
  coupling = K
)

cols <- c("#1b6ca8", "#d95f02", "#2a9d8f")
matplot(
  seq_len(n_days), t(coupled), type = "l", lty = 1, lwd = 2, col = cols,
  log = "y", xlab = "Day", ylab = "Infections (log scale)"
)
legend(
  "topleft", c("Town A", "Town B", "Town C"),
  col = cols, lwd = 2, bty = "n"
)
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

susceptible_share <- 1 - t(apply(sim$values, 1, cumsum)) / pop
old_par <- par(mfrow = c(1, 2), mar = c(4, 3.8, 1.5, 0.8))
matplot(
  days, t(sim$values), type = "l", lty = 1, lwd = 2, col = cols,
  xlab = "Day", ylab = "Daily infections"
)
abline(v = c(50, 56), lty = 3, col = "grey60")
matplot(
  days, t(susceptible_share), type = "l", lty = 1, lwd = 2, col = cols,
  ylim = c(0, 1), xlab = "Day", ylab = "Susceptible share"
)
abline(v = c(50, 56), lty = 3, col = "grey60")
legend(
  "bottomleft", c("Town A", "Town B", "Town C"),
  col = cols, lwd = 2, bty = "n"
)
```

![Infections and remaining susceptible share across three towns under
depletion and an
intervention.](composablerecurrences_files/figure-html/full-model-1.png)

``` r

par(old_par)
```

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

plot(
  days, sim$values[1, ], type = "l", lwd = 4, col = "grey80",
  xlab = "Day", ylab = "Town A infections",
  main = "Pausing and resuming at day 40"
)
lines(1:40, part1$values[1, ], lwd = 2, col = "#1b6ca8")
lines(41:75, part2$values[1, ], lwd = 2, lty = 2, col = "#d95f02")
abline(v = 40, lty = 3, col = "grey55")
legend(
  "topright", c("Continuous", "Part 1 (days 1-40)", "Part 2 (days 41-75)"),
  col = c("grey80", "#1b6ca8", "#d95f02"),
  lty = c(1, 1, 2), lwd = c(4, 2, 2), bty = "n", cex = 0.85
)
```

![Paused and resumed Town A daily infections overlaid on the continuous
simulation.](composablerecurrences_files/figure-html/state-resume-1.png)
