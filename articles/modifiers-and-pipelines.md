# Vaccination, waning, and movement modifiers

[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md)
composes ordered step modifiers at each time step without rewriting the
underlying renewal loop. Each modifier transforms the step demand
\\v\_{t,i}\\ and updates any internal compartment state it owns. These
built-in R modifiers cover common compartment, behavioural, and movement
patterns through the prebuilt C shared library. If you need custom
modifiers or couplings, automatic differentiation, GPU or Reactant
execution, or `Turing.jl` and [`EpiAware`](https://epiaware.org)
integration, use
[`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org)
directly in Julia.

``` r

library(composablerecurrences)
library(dplyr)
library(ggplot2)
library(tidyr)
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
```

Click to expand for plot code

``` r

days <- seq_len(n_days)
df_inf <- data.frame(
  day = days,
  `No vaccination` = run_base$values[1, ],
  `Vaccination + waning` = run_vax$values[1, ],
  check.names = FALSE
) |>
  pivot_longer(-day, names_to = "series", values_to = "value")

p1 <- ggplot(
  df_inf,
  aes(x = day, y = value, colour = series, linetype = series)
) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c(
      "No vaccination" = "grey45",
      "Vaccination + waning" = "#1b6ca8"
    ),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("No vaccination" = "dashed", "Vaccination + waning" = "solid"),
    name = NULL
  ) +
  labs(title = "Daily infections", x = "Day", y = "Infections") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

df_pools <- data.frame(
  day = days,
  `Pool 1 (unvaccinated)` = run_vax$trace[1, ] / 1000,
  `Pool 2 (vaccinated)` = run_vax$trace[2, ] / 1000,
  check.names = FALSE
) |>
  pivot_longer(-day, names_to = "pool", values_to = "thousands")

p2 <- ggplot(df_pools, aes(x = day, y = thousands, colour = pool)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c(
      "Pool 1 (unvaccinated)" = "#d95f02",
      "Pool 2 (vaccinated)" = "#2a9d8f"
    ),
    name = NULL
  ) +
  labs(title = "Susceptible pools", x = "Day", y = "Pool size (thousands)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
print(p1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p2, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
```

![Daily infections and unvaccinated versus vaccinated susceptible pool
trajectories.](modifiers-and-pipelines_files/figure-html/vaccination-1.png)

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
```

Click to expand for plot code

``` r

df_pipe <- data.frame(
  day = days,
  `Depletion only` = without_feedback$values[1, ],
  `With behavioural dampening` = with_feedback$values[1, ],
  check.names = FALSE
) |>
  pivot_longer(-day, names_to = "scenario", values_to = "infections")

ggplot(
  df_pipe,
  aes(x = day, y = infections, colour = scenario, linetype = scenario)
) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c(
      "Depletion only" = "grey45",
      "With behavioural dampening" = "#1b6ca8"
    ),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c(
      "Depletion only" = "dashed",
      "With behavioural dampening" = "solid"
    ),
    name = NULL
  ) +
  labs(x = "Day", y = "Town 1 infections") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
```

![Comparison of daily infections with and without recent-incidence
behavioural
dampening.](modifiers-and-pipelines_files/figure-html/pipeline-1.png)

Behavioural dampening flattens the epidemic wave into a lower, broader
plateau while preserving composable state tracking for
[`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md)
and
[`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md).

## Writing custom modifiers and couplings

The R package exposes the fixed set of compiled operators exported by
`libcomposablerecurrences`. In
[`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org),
modifiers and couplings are plain Julia structs that compose without C
ABI boundaries. Use Julia directly when you need custom transmission or
depletion laws, automatic differentiation across modifier parameters,
GPU or Reactant array execution, or full Bayesian inference with
`Turing.jl` and [`EpiAware`](https://epiaware.org). You can also access
the same C operators from Python via
[`composablerecurrences-py`](https://seabbs-bot.github.io/composablerecurrences-py/).
