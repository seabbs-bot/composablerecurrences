# composablerecurrences 0.0.0.1000

We are pleased to announce the initial release of `composablerecurrences`, bringing compiled discrete-time epidemic recurrences, reporting triangles, and real-time sequential Monte Carlo (`cr_smc()`, `cr_update()`, and `cr_smc2()`) to R with zero post-install setup.

![Online SMC2 updating as new case reports arrive](man/figures/realtime-smc2.gif)

Many infectious disease models mix discrete-time renewal equations with delay convolutions and right-truncated reporting triangles.
`composablerecurrences` composes these building blocks in compiled C and trimmed Julia via [`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org), while staging `libcomposablerecurrences` automatically during `R CMD INSTALL`.
Once initialised with `cr_smc2()`, `cr_update()` advances existing particle states step by step as daily case reports arrive rather than refitting earlier history.

## New features

* Added zero-copy `.Call` bindings to `libcomposablerecurrences` covering linear, coupled, and composable multi-modifier recurrences (`cr_recurrence_simple()`, `cr_recurrence_depletion()`, `cr_recurrence()`, `cr_step_particles()`).
* Added discrete delay convolutions and right-truncated reporting-triangle entrypoints (`cr_convolve()`, `cr_contributions()`, `cr_table_contributions()`).
* Added window aggregation and coupled Euler-Lotka growth-rate solvers (`cr_window_sums()`, `cr_growth()`).
* Added C-level sequential Monte Carlo (`cr_smc()`) and SMC2 (`cr_smc2()`) inference for multi-strata `R_t` using Negative Binomial observations by default (`0` selects Poisson), adaptive inner-particle expansion during PMMH rejuvenation (`max_particles`, `min_accept_rate`), right-truncated reporting-triangle nowcasting, and online step-by-step updates (`cr_update()`).
* Added an `R` badge to the hex logo (`man/figures/logo.png`).
* Added `src/Makevars` and `src/Makevars.win` install-time staging via `tools/configure.R` so `library(composablerecurrences)` runs without post-install setup.

## Learn more

* Getting started: `vignette("composablerecurrences")`
* Vaccination, waning, and movement modifiers: `vignette("modifiers-and-pipelines")`
* Delays and right-truncated reporting triangles: `vignette("reporting-triangles")`
* Real-time SMC2 and online updating: `vignette("realtime-smc")`
* Pure-R benchmarks: `vignette("benchmarks")`
* Comparing with `EpiNow2`: `vignette("comparing-with-epinow2")`
