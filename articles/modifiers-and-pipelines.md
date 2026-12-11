# Vaccination, waning, and movement modifiers

[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md)
composes ordered step modifiers at each time step without rewriting the
underlying renewal loop. Each modifier transforms the step demand
\\v\_{t,i}\\ and updates any internal compartment state it owns.

``` r

library(composablerecurrences)
```

## Multi-pool vaccination and waning immunity

[`cr_mod_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_depletion.md)
can track multiple susceptibility pools per stratum (`n_pools > 1L`)
connected by
[`cr_flow()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_flow.md)
transitions. Consider two pools in a town of \\N = 50{,}000\\ people:

- Pool 1 (unvaccinated, susceptibility weight \\w_1 = 1.0\\), starting
  at \\45{,}000\\.
- Pool 2 (vaccinated, susceptibility weight \\w_2 = 0.35\\), starting at
  \\5{,}000\\.

Each day, vaccination moves a share \\0.012\\ of Pool 1 into Pool 2,
while waning moves a share \\0.003\\ of Pool 2 back into Pool 1.
Infections draw across both pools weighted by \\w_p\\:

\\ \lambda_t = \frac{v_t}{N}, \qquad I\_{t,p} = S\_{t-1,p} \big(1 -
e^{-w_p \lambda_t}\big), \qquad I_t = I\_{t,1} + I\_{t,2}. \\

Setting `return_trace = TRUE` records the end-of-step pool counts in
`res$trace`.

``` r

gi <- c(0.10, 0.25, 0.35, 0.20, 0.10)
n_days <- 80L
pop <- 50000

flows <- list(
  cr_flow(from = 1L, to = 2L, demand = 0.012, form = "share"),
  cr_flow(from = 2L, to = 1L, demand = 0.003, form = "share")
)
vax_mod <- cr_mod_depletion(
  population = pop,
  form = "hazard",
  n_pools = 2L,
  weights = c(1.0, 0.35),
  init_pools = c(45000, 5000),
  flows = flows
)
no_vax_mod <- cr_mod_depletion(population = pop, form = "hazard")

seed <- rep(12, length(gi))
rt <- rep(1.55, n_days)

run_vax <- cr_recurrence(
  kernel = gi, gain = rt, history = seed,
  modifiers = list(vax_mod), return_trace = TRUE
)
run_base <- cr_recurrence(
  kernel = gi, gain = rt, history = seed,
  modifiers = list(no_vax_mod)
)

days <- seq_len(n_days)
old_par <- par(mfrow = c(1, 2), mar = c(4, 3.8, 1.5, 0.8))
plot(
  days, run_base$values[1, ], type = "l", lwd = 2, col = "grey45", lty = 2,
  xlab = "Day", ylab = "Daily infections"
)
lines(days, run_vax$values[1, ], lwd = 2, col = "#1b6ca8")
legend(
  "topright", c("No vaccination", "Vaccination + waning"),
  col = c("grey45", "#1b6ca8"), lty = c(2, 1), lwd = 2, bty = "n", cex = 0.85
)

plot(
  days, run_vax$trace[1, ] / 1000, type = "l", lwd = 2, col = "#d95f02",
  ylim = c(0, 50), xlab = "Day", ylab = "Pool size (thousands)"
)
lines(days, run_vax$trace[2, ] / 1000, lwd = 2, col = "#2a9d8f")
legend(
  "right", c("Pool 1 (unvaccinated)", "Pool 2 (vaccinated)"),
  col = c("#d95f02", "#2a9d8f"), lwd = 2, bty = "n", cex = 0.85
)
```

![Daily infections and unvaccinated versus vaccinated susceptible pool
trajectories.](modifiers-and-pipelines_files/figure-html/vaccination-1.png)

``` r

par(old_par)
```

Vaccination shifts people into the lower-risk pool and reduces peak
incidence by nearly half.

## Behavioural feedback and spatial redistribution

Modifiers compose in sequence inside `modifiers = list(...)`. Here we
combine three stages across two towns:

1.  `cr_mod_recent_exp(weights, coeff)` dampens transmission when recent
    incidence is high: \\ v'\_{t,i} = v\_{t,i} \exp\\\Big(\beta
    \sum\_{l=1}^{L_f} \alpha_l \\ I\_{t-l,i}\Big), \qquad \beta \< 0. \\
2.  [`cr_mod_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_depletion.md)
    draws infections from each town’s susceptible pool.
3.  [`cr_mod_redistribute()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_mod_redistribute.md)
    reallocates a small commuting share of newly infected cases between
    towns after depletion.

``` r

pop2 <- c(40000, 25000)
K2 <- cr_mixing_matrix(
  2L, mixing = "assortative", epsilon = 0.04, weights = pop2
)
move_mat <- matrix(c(0.97, 0.03, 0.03, 0.97), nrow = 2)

feedback <- cr_mod_recent_exp(weights = c(0.5, 0.3, 0.2), coeff = -0.0012)
deplete2 <- cr_mod_depletion(population = pop2, form = "hazard")
commute <- cr_mod_redistribute(matrix = move_mat)

seed2 <- rbind(rep(10, length(gi)), rep(0, length(gi)))
rt2 <- matrix(1.7, nrow = 2, ncol = n_days)

with_feedback <- cr_recurrence(
  kernel = gi, gain = rt2, history = seed2, coupling = K2,
  modifiers = list(feedback, deplete2, commute)
)
without_feedback <- cr_recurrence(
  kernel = gi, gain = rt2, history = seed2, coupling = K2,
  modifiers = list(deplete2, commute)
)

plot(
  days, without_feedback$values[1, ], type = "l", lwd = 2, lty = 2,
  col = "grey45", xlab = "Day", ylab = "Town 1 infections"
)
lines(days, with_feedback$values[1, ], lwd = 2, col = "#1b6ca8")
legend(
  "topright", c("Depletion only", "With behavioural dampening"),
  col = c("grey45", "#1b6ca8"), lty = c(2, 1), lwd = 2, bty = "n"
)
```

![Comparison of daily infections with and without recent-incidence
behavioural
dampening.](modifiers-and-pipelines_files/figure-html/pipeline-1.png)

Behavioural dampening flattens the epidemic wave into a lower, broader
plateau while preserving composable state tracking for
[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md)
and
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md).
