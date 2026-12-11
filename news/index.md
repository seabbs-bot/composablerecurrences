# Changelog

## composablerecurrences 0.0.0.1000

We are pleased to announce the initial release of
`composablerecurrences`, bringing compiled discrete-time epidemic
recurrences, reporting triangles, and a real-time sequential Monte Carlo
taster
([`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md),
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md),
and
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md))
to R with zero post-install setup.

![Real-time Negative Binomial SMC2 nowcasts and Rt estimates across
reporting horizons](reference/figures/realtime-smc2.gif)

Real-time Negative Binomial SMC2 nowcasts and Rt estimates across
reporting horizons

Many infectious disease models mix discrete-time renewal equations with
delay convolutions and right-truncated reporting triangles.
`composablerecurrences` composes these building blocks in compiled C and
trimmed Julia via
[`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org),
while staging `libcomposablerecurrences` automatically during
`R CMD INSTALL`. Once initialised with
[`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md),
[`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md)
advances existing particle states step by step as daily case reports
arrive rather than refitting earlier history.

### New features

- Added zero-copy `.Call` bindings to `libcomposablerecurrences`
  covering linear, coupled, and composable multi-modifier recurrences
  ([`cr_recurrence_simple()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_simple.md),
  [`cr_recurrence_depletion()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence_depletion.md),
  [`cr_recurrence()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_recurrence.md),
  [`cr_step_particles()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_step_particles.md)).
- Added discrete delay convolutions and right-truncated
  reporting-triangle entrypoints
  ([`cr_convolve()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_convolve.md),
  [`cr_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_contributions.md),
  [`cr_table_contributions()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_table_contributions.md)).
- Added window aggregation and coupled Euler-Lotka growth-rate solvers
  ([`cr_window_sums()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_window_sums.md),
  [`cr_growth()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_growth.md)).
- Added C-level sequential Monte Carlo
  ([`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md))
  and SMC2
  ([`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md))
  inference for multi-strata `R_t`, adaptive inner-particle expansion
  (`max_particles`, `min_accept_rate`), reporting-triangle nowcasting,
  and online updates
  ([`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md)).
- Defaulted
  [`cr_smc()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc.md)
  and
  [`cr_smc2()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_smc2.md)
  to Negative Binomial observations (`0` selects Poisson).
- Added an `R` badge to the hex logo (`man/figures/logo.png`).
- Added `src/Makevars` and `src/Makevars.win` install-time staging via
  `tools/configure.R` so
  [`library(composablerecurrences)`](https://seabbs-bot.github.io/composablerecurrences/)
  runs without post-install setup.

### Learn more

- Getting started:
  [`vignette("composablerecurrences")`](https://seabbs-bot.github.io/composablerecurrences/articles/composablerecurrences.md)
- Vaccination, waning, and movement modifiers:
  [`vignette("modifiers-and-pipelines")`](https://seabbs-bot.github.io/composablerecurrences/articles/modifiers-and-pipelines.md)
- Delays and right-truncated reporting triangles:
  [`vignette("reporting-triangles")`](https://seabbs-bot.github.io/composablerecurrences/articles/reporting-triangles.md)
- Real-time SMC2 and online updating:
  [`vignette("realtime-smc")`](https://seabbs-bot.github.io/composablerecurrences/articles/realtime-smc.md)
- Pure-R benchmarks:
  [`vignette("benchmarks")`](https://seabbs-bot.github.io/composablerecurrences/articles/benchmarks.md)
- Comparing with `EpiNow2`:
  [`vignette("comparing-with-epinow2")`](https://seabbs-bot.github.io/composablerecurrences/articles/comparing-with-epinow2.md)
