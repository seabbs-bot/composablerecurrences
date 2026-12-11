# composablerecurrences 0.1.0.9000

* Moved the entire Negative Binomial SMC and SMC2 engine into trimmed Julia (`libcomposablerecurrences` ABI v2 via `clib-v0.2.0`), reducing `src/cr_smc.c` to a thin `.Call` forwarder.
* Enforced strictly Negative Binomial observation likelihoods (`dispersion > 0`) across `cr_smc()` and `cr_smc2()`.
* Added `cr_compose_delays()` and `EpiNow2`-style multi-stage delay chains via `delay = list(...)`.
* Added daily-case right-truncation PMF nowcasting (`truncation`) and general AR(`p`) latent `log R_t` persistence (`phi` vector in `cr_smc()`, `ar_order` in `cr_smc2()`).
* Added fixed (`dow_effect`, `start_dow`) and joint Bayesian (`week_effect`, `week_length`, `dow_prior_sd`) day-of-week multipliers.
* Added weighted empirical-covariance random-walk (`"rw_cov"`), Chopin independent Gaussian (`"independent"`), and diagonal (`"rw_diag"`) PMMH proposals in `cr_smc2()`.

# composablerecurrences 0.0.0.1000

We are pleased to announce the initial release of `composablerecurrences`, bringing compiled discrete-time epidemic recurrences, reporting triangles, and a real-time sequential Monte Carlo taster (`cr_smc()`, `cr_update()`, and `cr_smc2()`) to R with zero post-install setup.

![Real-time Negative Binomial SMC2 nowcasts and Rt estimates across reporting horizons](man/figures/realtime-smc2.gif)

Many infectious disease models mix discrete-time renewal equations with delay convolutions and right-truncated reporting triangles.
`composablerecurrences` composes these building blocks in compiled C and trimmed Julia via [`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org), while staging `libcomposablerecurrences` automatically during `R CMD INSTALL`.
Once initialised with `cr_smc2()`, `cr_update()` advances existing particle states step by step as daily case reports arrive rather than refitting earlier history.

## New features

* Added zero-copy `.Call` bindings to `libcomposablerecurrences` covering linear, coupled, and composable multi-modifier recurrences (`cr_recurrence_simple()`, `cr_recurrence_depletion()`, `cr_recurrence()`, `cr_step_particles()`).
* Added discrete delay convolutions and right-truncated reporting-triangle entrypoints (`cr_convolve()`, `cr_contributions()`, `cr_table_contributions()`).
* Added window aggregation and coupled Euler-Lotka growth-rate solvers (`cr_window_sums()`, `cr_growth()`).
* Added C-level sequential Monte Carlo (`cr_smc()`) and SMC2 (`cr_smc2()`) inference for multi-strata `R_t`, adaptive inner-particle expansion (`max_particles`, `min_accept_rate`), reporting-triangle nowcasting, and online updates (`cr_update()`).
* Defaulted `cr_smc()` and `cr_smc2()` to Negative Binomial observations (`0` selects Poisson).
* Added an `R` badge to the hex logo (`man/figures/logo.png`).
* Added `src/Makevars` and `src/Makevars.win` install-time staging via `tools/configure.R` so `library(composablerecurrences)` runs without post-install setup.

## Learn more

* Getting started: `vignette("composablerecurrences")`
* Vaccination, waning, and movement modifiers: `vignette("modifiers-and-pipelines")`
* Delays and right-truncated reporting triangles: `vignette("reporting-triangles")`
* Real-time SMC2 and online updating: `vignette("realtime-smc")`
* Pure-R benchmarks: `vignette("benchmarks")`
* Comparing with `EpiNow2`: `vignette("comparing-with-epinow2")`
