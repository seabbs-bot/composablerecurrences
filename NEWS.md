# composablerecurrences 0.0.0.1000

## New features

* Added zero-copy `.Call` bindings to `libcomposablerecurrences` covering linear, coupled, and composable multi-modifier recurrences (`cr_recurrence_simple()`, `cr_recurrence_depletion()`, `cr_recurrence()`, `cr_step_particles()`).
* Added discrete delay convolutions and right-truncated reporting-triangle entrypoints (`cr_convolve()`, `cr_contributions()`, `cr_table_contributions()`).
* Added window aggregation and coupled Euler-Lotka growth-rate solvers (`cr_window_sums()`, `cr_growth()`).
* Added C-level sequential Monte Carlo (`cr_smc()`) and SMC2 (`cr_smc2()`) inference for multi-strata `R_t`, right-truncated reporting-triangle nowcasting, and online step-by-step updates (`cr_update()`).
* Added `src/Makevars` and `src/Makevars.win` install-time staging via `tools/configure.R` so `library(composablerecurrences)` runs without post-install setup.
