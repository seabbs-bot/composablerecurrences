# Performance compared with pure R

All `composablerecurrences` operators execute inside compiled C and
trimmed Julia via zero-copy `.Call` bindings
(`libcomposablerecurrences`). Here we benchmark four core workloads
against idiomatic pure-R implementations and
[`stats::convolve()`](https://rdrr.io/r/stats/convolve.html).

``` r

library(composablerecurrences)
library(dplyr)
library(ggplot2)
```

## Pure-R baselines and timing harness

We define plain-R equivalents for:

1.  **Delay convolution** (`T = 4,000` steps, `L = 60` lags) against
    both a pure-R loop and `stats::convolve(..., type = "open")`.
2.  **Coupled multi-strata recurrence with depletion** (`S = 20` strata,
    `T = 200` days, `L = 15` lags).
3.  **Right-truncated reporting triangle** (`S = 10` strata, `T = 250`
    days, `L = 20` lags).
4.  **Batched particle stepper** (`P = 200` particles, `S = 4` strata,
    `T = 100` days).

Click to expand for pure-R baseline functions and benchmark code

``` r

bench_median_ms <- function(expr_fn, n_rep = 5L) {
  expr_fn()
  times <- numeric(n_rep)
  for (i in seq_len(n_rep)) {
    t0 <- proc.time()[["elapsed"]]
    expr_fn()
    times[i] <- (proc.time()[["elapsed"]] - t0) * 1000
  }
  return(stats::median(times))
}

r_convolve_loop <- function(x, w) {
  n <- length(x)
  lw <- length(w)
  out <- numeric(n)
  for (t in seq_len(n)) {
    acc <- 0.0
    k_max <- min(lw, t)
    for (k in seq_len(k_max)) {
      acc <- acc + w[k] * x[t - k + 1L]
    }
    out[t] <- acc
  }
  return(out)
}

r_depletion_loop <- function(gi, rt, pop, K, hist) {
  S <- nrow(rt)
  T_len <- ncol(rt)
  L <- length(gi)
  buf <- cbind(hist, matrix(0.0, nrow = S, ncol = T_len))
  susc <- pop
  for (t in seq_len(T_len)) {
    pos <- L + t
    p <- numeric(S)
    for (i in seq_len(S)) {
      acc <- 0.0
      for (l in seq_len(L)) {
        acc <- acc + gi[l] * buf[i, pos - l]
      }
      p[i] <- acc
    }
    q <- as.double(K %*% p)
    v <- rt[, t] * q
    inf <- susc * (1.0 - exp(-v / pop))
    susc <- susc * exp(-v / pop)
    buf[, pos] <- inf
  }
  return(buf[, (L + 1L):(L + T_len), drop = FALSE])
}

r_contributions_loop <- function(x, w, stop_day) {
  S <- nrow(x)
  T_len <- ncol(x)
  L <- length(w)
  out <- array(0.0, dim = c(S, L, T_len))
  for (s in seq_len(T_len)) {
    for (l in seq_len(L)) {
      if (s + l - 1L <= stop_day) {
        out[, l, s] <- w[l] * x[, s]
      }
    }
  }
  return(out)
}

# 1. Convolution
x_conv <- seq(1, 4000, by = 1.0)
w_conv <- exp(-0.15 * seq(0, 59))
w_conv <- w_conv / sum(w_conv)

# 2. Multi-strata recurrence with depletion
S_dep <- 20L
T_dep <- 200L
L_dep <- 15L
gi_dep <- exp(-0.25 * seq_len(L_dep))
gi_dep <- gi_dep / sum(gi_dep)
rt_dep <- matrix(1.3, nrow = S_dep, ncol = T_dep)
pop_dep <- rep(50000, S_dep)
K_dep <- cr_mixing_matrix(S_dep, mixing = "assortative", epsilon = 0.05)
hist_dep <- matrix(10.0, nrow = S_dep, ncol = L_dep)

# 3. Right-truncated reporting triangle
S_tri <- 10L
T_tri <- 250L
L_tri <- 20L
x_tri <- matrix(50.0, nrow = S_tri, ncol = T_tri)
w_tri <- exp(-0.2 * seq(0, L_tri - 1L))
w_tri <- w_tri / sum(w_tri)

# 4. Batched particle stepping
P_bat <- 200L
S_bat <- 4L
T_bat <- 100L
L_bat <- 6L
gi_bat <- c(0.1, 0.25, 0.3, 0.2, 0.1, 0.05)
rt_bat <- array(1.2, dim = c(S_bat, T_bat, P_bat))
hist_bat <- array(10.0, dim = c(S_bat, L_bat, P_bat))
K_bat <- cr_mixing_matrix(S_bat, mixing = "assortative", epsilon = 0.05)
pop_bat <- rep(50000, S_bat)
```

Click to expand for timing measurements

``` r

t_cr_conv <- bench_median_ms(function() {
  cr_convolve(x_conv, kernel = w_conv)
}, n_rep = 11L)
t_stats_conv <- bench_median_ms(function() {
  stats::convolve(x_conv, rev(w_conv), type = "open")[seq_along(x_conv)]
}, n_rep = 11L)
t_r_conv <- bench_median_ms(function() {
  r_convolve_loop(x_conv, w_conv)
}, n_rep = 5L)

t_cr_dep <- bench_median_ms(function() {
  cr_recurrence_depletion(
    gi_dep, rt_dep, population = pop_dep, history = hist_dep, coupling = K_dep
  )
}, n_rep = 7L)
t_r_dep <- bench_median_ms(function() {
  r_depletion_loop(gi_dep, rt_dep, pop_dep, K_dep, hist_dep)
}, n_rep = 5L)

t_cr_tri <- bench_median_ms(function() {
  cr_contributions(
    x_tri, kernel = w_tri, stop = T_tri, indexing = "primary"
  )
}, n_rep = 7L)
t_r_tri <- bench_median_ms(function() {
  r_contributions_loop(x_tri, w_tri, T_tri)
}, n_rep = 5L)

t_cr_bat <- bench_median_ms(function() {
  cr_step_particles(
    kernel = gi_bat, gain = rt_bat, history = hist_bat,
    coupling = K_bat, modifiers = list(cr_mod_depletion(pop_bat)),
    n_times = T_bat
  )
}, n_rep = 5L)
t_r_bat <- bench_median_ms(function() {
  for (p in seq_len(30L)) {
    r_depletion_loop(
      gi_bat, rt_bat[, , p], pop_bat, K_bat, hist_bat[, , p]
    )
  }
}, n_rep = 3L) * (P_bat / 30.0)

bench_df <- data.frame(
  task = factor(
    c(
      "Convolution vs R loop",
      "Convolution vs stats::convolve",
      "Coupled depletion vs R loop",
      "Reporting triangle vs R loop",
      "Batched particles vs R loop"
    ),
    levels = rev(c(
      "Convolution vs R loop",
      "Convolution vs stats::convolve",
      "Coupled depletion vs R loop",
      "Reporting triangle vs R loop",
      "Batched particles vs R loop"
    ))
  ),
  cr_ms = c(t_cr_conv, t_cr_conv, t_cr_dep, t_cr_tri, t_cr_bat),
  r_ms = c(t_r_conv, t_stats_conv, t_r_dep, t_r_tri, t_r_bat)
) |>
  mutate(speedup = r_ms / pmax(cr_ms, 0.01))
```

## Measured speedups

Click to expand for plot code

``` r

ggplot(bench_df, aes(x = task, y = speedup)) +
  geom_col(fill = "#1b6ca8", width = 0.62) +
  geom_text(
    aes(label = sprintf("%.1fx", speedup)),
    hjust = -0.15, size = 3.5, colour = "grey20"
  ) +
  coord_flip(clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(
    title = "Speedup of composablerecurrences over R baselines",
    x = NULL,
    y = "Relative speedup (baseline elapsed / composablerecurrences elapsed)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(6, 28, 6, 6)
  )
```

![Relative speedup of composablerecurrences C bindings compared with
pure-R loops and
stats::convolve.](benchmarks_files/figure-html/benchmark-plot-1.png)

Notice why the speedup structure varies across tasks:

- **Discrete recurrences
  ([`cr_recurrence_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_depletion.md),
  [`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md))**:
  Every time step depends on the previous step, so R cannot vectorise
  the time loop without `for` overhead, whereas compiled C loops avoid
  per-step interpreter dispatch and intermediate matrix allocations.
- **Short and moderate convolutions**:
  [`stats::convolve()`](https://rdrr.io/r/stats/convolve.html) uses an
  FFT across a zero-padded vector, whereas
  [`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md)
  evaluates direct column-major inner products without FFT setup when
  \\L\\ is small to moderate, and adds native support for time-varying
  kernels, histories, and right-truncated triangles.
- **Inference scale**: Calling
  [`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md),
  [`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md),
  or
  [`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md)
  keeps the entire particle filter inside C without copying particle
  arrays back and forth to R.
