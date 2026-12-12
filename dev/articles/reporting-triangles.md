# Delays, reporting triangles, and right truncation

Surveillance data are almost always delayed and right-truncated.
Infections with onset on day \\s\\ and reporting delay \\l \in \\0,
\dots, L_w - 1\\\\ arrive on report day \\t = s + l\\. When data are
extracted at assessment day \\T\\, any cell with \\s + l \> T\\ has not
yet been observed.

``` r

library(composablerecurrences)
library(dplyr)
library(ggplot2)
library(tidyr)
```

## Expected reporting triangles and right truncation

Given primary infections \\I_s\\, ascertainment \\\rho_t\\, and delay
weights \\w_l\\ (lag 0 first), the expected count from onset day \\s\\
reported at delay \\l\\ is

\\ M\_{l,s} = \begin{cases} \rho\_{s+l} \\ w_l \\ I_s, & s + l \le
T\_{\text{stop}}, \\ 0, & s + l \> T\_{\text{stop}}. \end{cases} \\

[`cr_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_contributions.md)
computes this table in two indexing orientations:

- `indexing = "primary"` indexes columns by onset day \\s\\ and rows by
  lag \\l\\, giving the expected reporting triangle truncated at `stop`.
- `indexing = "secondary"` indexes columns by report day \\t = s + l\\,
  so column sums equal
  [`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md).

``` r

gi <- c(0.2, 0.5, 0.3)
delay <- c(0.10, 0.35, 0.30, 0.15, 0.10)
infections <- cr_recurrence_simple(
  gi = gi, rt = rep(1.35, 14), history = c(6, 8, 10)
)

# Right-truncated at assessment day 14
tri_trunc <- cr_contributions(
  infections, kernel = delay, gain = 0.8, stop = 14L, indexing = "primary"
)

# Full eventual triangle once all lags have arrived (stop = 14 + 5 - 1 = 18)
tri_full <- cr_contributions(
  infections, kernel = delay, gain = 0.8, stop = 18L, indexing = "primary"
)

# Secondary indexing decomposes daily reports by lag
sec <- cr_contributions(
  infections, kernel = delay, gain = 0.8, stop = 14L, indexing = "secondary"
)
conv_daily <- cr_convolve(infections, kernel = delay, gain = 0.8)
stopifnot(max(abs(colSums(sec) - conv_daily)) < 1e-10)
```

In the reporting-triangle heatmap on day 14, cells in the lower-right
corner (\\s + l \> 14\\) are structurally zero because those reports
have not yet arrived. Comparing column sums of `tri_trunc` and
`tri_full` shows the resulting right-truncation gap on recent onset
days:

Click to expand for plot code

``` r

days <- seq_along(infections)
lags <- seq_len(nrow(tri_trunc)) - 1L

df_heat <- expand.grid(lag = lags, day = days) |>
  mutate(expected = as.vector(tri_trunc))

p_heat <- ggplot(df_heat, aes(x = day, y = lag, fill = expected)) +
  geom_tile() +
  geom_abline(
    intercept = 14.5, slope = -1,
    linetype = "dashed", colour = "#d95f02", linewidth = 0.8
  ) +
  scale_fill_gradient(low = "#f7fbff", high = "#1b6ca8", name = "Cases") +
  labs(title = "Day-14 triangle", x = "Onset day", y = "Reporting lag (days)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid = element_blank())

df_tot <- data.frame(
  day = days,
  `Eventual total` = colSums(tri_full),
  `Observed by day 14` = colSums(tri_trunc),
  check.names = FALSE
) |>
  pivot_longer(-day, names_to = "series", values_to = "cases")

p_tot <- ggplot(
  df_tot,
  aes(x = day, y = cases, colour = series, linetype = series, shape = series)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_colour_manual(
    values = c("Eventual total" = "#1b6ca8", "Observed by day 14" = "#d95f02"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("Eventual total" = "solid", "Observed by day 14" = "dashed"),
    name = NULL
  ) +
  scale_shape_manual(
    values = c("Eventual total" = 16, "Observed by day 14" = 1),
    name = NULL
  ) +
  labs(
    title = "Truncation by onset day",
    x = "Onset day", y = "Reported cases"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p_heat, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_tot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
```

![Day-14 reporting-triangle heatmap and eventual versus truncated onset
totals.](reporting-triangles_files/figure-html/truncation-plot-1.png)

## Cutting observed reporting triangles to an assessment date

In retrospective evaluation, you often hold a complete observed
reporting triangle and want to replay how it looked on an earlier day
\\T_0\\. `cr_table_contributions(table, stop = T_0)` zeroes cells with
\\s + l \> T_0\\ using the exact same cut and dimensions as
`cr_contributions(..., indexing = "primary")`.

``` r

set.seed(11)
obs_full <- matrix(
  rnbinom(length(tri_full), mu = as.double(tri_full), size = 15),
  nrow = nrow(tri_full), ncol = ncol(tri_full)
)
obs_day12 <- cr_table_contributions(obs_full, stop = 12L)
```

Click to expand for plot code

``` r

df_cut <- bind_rows(
  data.frame(day = days, cases = colSums(obs_full), status = "Complete sample"),
  data.frame(
    day = seq_len(ncol(obs_day12)),
    cases = colSums(obs_day12),
    status = "Cut at day 12"
  )
)

ggplot(
  df_cut,
  aes(x = day, y = cases, colour = status, linetype = status, shape = status)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_vline(xintercept = 12, linetype = "dotted", colour = "grey55") +
  scale_colour_manual(
    values = c("Complete sample" = "#1b6ca8", "Cut at day 12" = "#d95f02"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("Complete sample" = "solid", "Cut at day 12" = "dashed"),
    name = NULL
  ) +
  scale_shape_manual(
    values = c("Complete sample" = 16, "Cut at day 12" = 1),
    name = NULL
  ) +
  labs(
    title = "Replaying reporting status at day 12",
    x = "Onset day", y = "Observed cases by onset"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Simulated eventual onset counts compared with an observed cut on day
12.](reporting-triangles_files/figure-html/table-cut-1.png)

## Cohort-varying delay distributions

Reporting delays often shorten over an outbreak as testing capacity
expands. `cr_kernel(..., time_varying = TRUE, indexing = "primary")`
attaches a distinct lag PMF to each onset cohort \\s\\ (an \\L_w \times
T\\ matrix):

``` r

w_slow <- c(0.05, 0.15, 0.30, 0.30, 0.20)
w_fast <- c(0.25, 0.40, 0.20, 0.10, 0.05)
mix_seq <- seq(0, 1, length.out = 14)
w_mat <- outer(w_slow, 1 - mix_seq) + outer(w_fast, mix_seq)

k_cohort <- cr_kernel(w_mat, time_varying = TRUE, indexing = "primary")
tri_cohort <- cr_contributions(
  infections, kernel = k_cohort, gain = 0.8, stop = 14L, indexing = "primary"
)
```

Click to expand for plot code

``` r

df_pmf <- data.frame(
  lag = lags,
  `Day 1 (slow)` = w_slow,
  `Day 14 (fast)` = w_fast,
  check.names = FALSE
) |>
  pivot_longer(-lag, names_to = "cohort", values_to = "prob")

p_pmf <- ggplot(
  df_pmf,
  aes(x = lag, y = prob, colour = cohort, linetype = cohort, shape = cohort)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_colour_manual(
    values = c("Day 1 (slow)" = "#d95f02", "Day 14 (fast)" = "#2a9d8f"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("Day 1 (slow)" = "dashed", "Day 14 (fast)" = "solid"),
    name = NULL
  ) +
  scale_shape_manual(
    values = c("Day 1 (slow)" = 1, "Day 14 (fast)" = 16),
    name = NULL
  ) +
  labs(
    title = "Cohort delay shift",
    x = "Reporting lag (days)", y = "Probability"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

df_cmp <- data.frame(
  day = days,
  `Cohort-varying` = colSums(tri_cohort),
  `Constant delay` = colSums(tri_trunc),
  check.names = FALSE
) |>
  pivot_longer(-day, names_to = "model", values_to = "cases")

p_cmp <- ggplot(
  df_cmp,
  aes(x = day, y = cases, colour = model, linetype = model, shape = model)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_colour_manual(
    values = c("Cohort-varying" = "#2a9d8f", "Constant delay" = "#1b6ca8"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("Cohort-varying" = "solid", "Constant delay" = "dashed"),
    name = NULL
  ) +
  scale_shape_manual(
    values = c("Cohort-varying" = 16, "Constant delay" = 1),
    name = NULL
  ) +
  labs(
    title = "Day-14 onset totals",
    x = "Onset day", y = "Cases observed by day 14"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p_pmf, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p_cmp, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
```

![Early slow versus late fast delay distributions and day-14 onset
totals under cohort-varying versus constant
delays.](reporting-triangles_files/figure-html/cohort-delay-1.png)

## Forward-reading transposed convolutions

`cr_convolve(..., transpose = TRUE)` evaluates the adjoint operator

\\ \tilde{y}\_s = \sum\_{l=0}^{L_w - 1} w\_{l} \\ x\_{s+l}, \\

which maps future-indexed weights or score terms back onto primary onset
times. For any equal-length vectors \\a\\ and \\b\\, \\\langle a, K b
\rangle = \langle K^\top a, b \rangle\\:

``` r

a <- seq(1, 14)
fwd <- cr_convolve(infections, kernel = delay)
adj <- cr_convolve(a, kernel = delay, transpose = TRUE)
stopifnot(abs(sum(a * fwd) - sum(adj * infections)) < 1e-10)
```

Click to expand for plot code

``` r

df_adj <- data.frame(
  day = days,
  `Report-day weight a_t` = a,
  `Adjoint K^T a by onset` = adj,
  check.names = FALSE
) |>
  pivot_longer(-day, names_to = "series", values_to = "weight")

ggplot(
  df_adj,
  aes(x = day, y = weight, colour = series, linetype = series)
) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c(
      "Report-day weight a_t" = "grey45",
      "Adjoint K^T a by onset" = "#1b6ca8"
    ),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c(
      "Report-day weight a_t" = "dashed",
      "Adjoint K^T a by onset" = "solid"
    ),
    name = NULL
  ) +
  labs(
    title = "Adjoint maps report-day weights back to onset",
    x = "Day", y = "Weight"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Forward report-day weights and backward-reading adjoint weights mapped
onto onset
days.](reporting-triangles_files/figure-html/transpose-identity-1.png)
