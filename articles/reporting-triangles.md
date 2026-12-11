# Delays, reporting triangles, and right truncation

Surveillance data are almost always delayed and right-truncated.
Infections with onset on day \\s\\ and reporting delay \\l \in \\0,
\dots, L_w - 1\\\\ arrive on report day \\t = s + l\\. When data are
extracted at assessment day \\T\\, any cell with \\s + l \> T\\ has not
yet been observed.

``` r

library(composablerecurrences)
```

## Expected reporting triangles and right truncation

Given primary infections \\I_s\\, ascertainment \\\rho_t\\, and delay
weights \\w_l\\ (lag 0 first), the expected count from onset day \\s\\
reported at delay \\l\\ is

\\ M\_{l,s} = \begin{cases} \rho\_{s+l} \\ w_l \\ I_s, & s + l \le
T\_{\text{stop}}, \\ 0, & s + l \> T\_{\text{stop}}. \end{cases} \\

[`cr_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_contributions.md)
computes this table in two indexing orientations:

- `indexing = "primary"` indexes columns by onset day \\s\\ and rows by
  lag \\l\\, giving the expected reporting triangle truncated at `stop`.
- `indexing = "secondary"` indexes columns by report day \\t = s + l\\,
  so column sums equal
  [`cr_convolve()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_convolve.md).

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

``` r

days <- seq_along(infections)
lags <- seq_len(nrow(tri_trunc)) - 1L
old_par <- par(mfrow = c(1, 2), mar = c(4, 3.8, 1.8, 0.8))
image(
  x = days, y = lags, z = t(tri_trunc),
  col = hcl.colors(24, "YlGnBu", rev = TRUE),
  xlab = "Onset day", ylab = "Reporting lag (days)",
  main = "Day-14 triangle"
)
abline(a = 14.5, b = -1, lty = 2, lwd = 1.5, col = "#d95f02")

plot(
  days, colSums(tri_full), type = "b", pch = 16, lwd = 2, col = "#1b6ca8",
  xlab = "Onset day", ylab = "Reported cases by onset day",
  main = "Truncation by onset day"
)
lines(
  days, colSums(tri_trunc), type = "b", pch = 1, lwd = 2, lty = 2,
  col = "#d95f02"
)
legend(
  "topleft", c("Eventual total", "Observed by day 14"),
  col = c("#1b6ca8", "#d95f02"), lty = c(1, 2), pch = c(16, 1),
  lwd = 2, bty = "n", cex = 0.85
)
```

![Day-14 reporting-triangle heatmap and eventual versus truncated onset
totals.](reporting-triangles_files/figure-html/truncation-plot-1.png)

``` r

par(old_par)
```

## Cutting observed reporting triangles to an assessment date

In retrospective evaluation, you often hold a complete observed
reporting triangle and want to replay how it looked on an earlier day
\\T_0\\. `cr_table_contributions(table, stop = T_0)` zeroes cells with
\\s + l \> T_0\\ using the exact same cut and dimensions as
`cr_contributions(..., indexing = "primary")`.

``` r

set.seed(11)
obs_full <- matrix(
  rpois(length(tri_full), as.double(tri_full)),
  nrow = nrow(tri_full), ncol = ncol(tri_full)
)
obs_day12 <- cr_table_contributions(obs_full, stop = 12L)

plot(
  days, colSums(obs_full), type = "b", pch = 16, lwd = 2, col = "#1b6ca8",
  xlab = "Onset day", ylab = "Observed cases by onset",
  main = "Replaying reporting status at day 12"
)
lines(
  seq_len(ncol(obs_day12)), colSums(obs_day12),
  type = "b", pch = 1, lwd = 2, lty = 2, col = "#d95f02"
)
abline(v = 12, lty = 3, col = "grey55")
legend(
  "topleft", c("Complete sample", "Cut at day 12"),
  col = c("#1b6ca8", "#d95f02"), lty = c(1, 2), pch = c(16, 1),
  lwd = 2, bty = "n", cex = 0.85
)
```

![Simulated eventual onset counts compared with an observed cut on day
12.](reporting-triangles_files/figure-html/table-cut-1.png)

## Cohort-varying delay distributions

Reporting delays often shorten over an outbreak as testing capacity
expands. `cr_kernel(..., time_varying = TRUE, indexing = "primary")`
attaches a distinct lag PMF to each onset cohort \\s\\ (an \\L_w \times
T\\ matrix):

``` r

# Delay shifts from slower to faster across the 14 onset days
w_slow <- c(0.05, 0.15, 0.30, 0.30, 0.20)
w_fast <- c(0.25, 0.40, 0.20, 0.10, 0.05)
mix_seq <- seq(0, 1, length.out = 14)
w_mat <- outer(w_slow, 1 - mix_seq) + outer(w_fast, mix_seq)

k_cohort <- cr_kernel(w_mat, time_varying = TRUE, indexing = "primary")
tri_cohort <- cr_contributions(
  infections, kernel = k_cohort, gain = 0.8, stop = 14L, indexing = "primary"
)

old_par <- par(mfrow = c(1, 2), mar = c(4, 3.8, 1.8, 0.8))
plot(
  lags, w_slow, type = "b", pch = 1, lwd = 2, lty = 2, col = "#d95f02",
  ylim = c(0, 0.45), xlab = "Reporting lag (days)", ylab = "Probability",
  main = "Cohort delay shift"
)
lines(lags, w_fast, type = "b", pch = 16, lwd = 2, col = "#2a9d8f")
legend(
  "topright", c("Day 1 (slow)", "Day 14 (fast)"),
  col = c("#d95f02", "#2a9d8f"), lty = c(2, 1), pch = c(1, 16),
  lwd = 2, bty = "n", cex = 0.85
)

plot(
  days, colSums(tri_cohort), type = "b", pch = 16, lwd = 2, col = "#2a9d8f",
  xlab = "Onset day", ylab = "Cases observed by day 14",
  main = "Day-14 onset totals"
)
lines(
  days, colSums(tri_trunc), type = "b", pch = 1, lwd = 2, lty = 2,
  col = "#1b6ca8"
)
legend(
  "topleft", c("Cohort-varying", "Constant delay"),
  col = c("#2a9d8f", "#1b6ca8"), lty = c(1, 2), pch = c(16, 1),
  lwd = 2, bty = "n", cex = 0.85
)
```

![Early slow versus late fast delay distributions and day-14 onset
totals under cohort-varying versus constant
delays.](reporting-triangles_files/figure-html/cohort-delay-1.png)

``` r

par(old_par)
```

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

plot(
  days, adj, type = "b", pch = 16, lwd = 2, col = "#1b6ca8",
  ylim = c(0, max(a, adj)), xlab = "Day", ylab = "Weight",
  main = "Adjoint maps report-day weights back to onset"
)
lines(days, a, lwd = 2, lty = 2, col = "grey45")
legend(
  "topleft", c("Report-day weight a_t", "Adjoint K^T a by onset"),
  col = c("grey45", "#1b6ca8"), lty = c(2, 1), pch = c(NA, 16),
  lwd = 2, bty = "n", cex = 0.85
)
```

![Forward convolved report profile and backward-reading adjoint weights
mapped onto onset
days.](reporting-triangles_files/figure-html/transpose-identity-1.png)
