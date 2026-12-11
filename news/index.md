# Changelog

## composablerecurrences 0.0.0.1000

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
  inference for multi-strata `R_t`, right-truncated reporting-triangle
  nowcasting, and online step-by-step updates
  ([`cr_update()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_update.md)).
- Added `src/Makevars` and `src/Makevars.win` install-time staging via
  `tools/configure.R` so
  [`library(composablerecurrences)`](https://seabbs-bot.github.io/composablerecurrences/)
  runs without post-install setup.
