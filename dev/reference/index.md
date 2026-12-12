# Package index

## Recurrences and modifiers

Discrete-time renewal equations, couplings, and step modifiers.

- [`cr_flow()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_flow.md)
  : Specify a multi-pool flow inside a depletion modifier
- [`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md)
  : Specify a discrete lag kernel with explicit shape and time indexing
- [`cr_mod_allocate()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_allocate.md)
  : Grouped capacity or total allocation modifier
- [`cr_mod_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_depletion.md)
  : Susceptible and multi-compartment depletion modifier
- [`cr_mod_recent_exp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_recent_exp.md)
  : Recent-incidence exponential feedback modifier
- [`cr_mod_redistribute()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_redistribute.md)
  : Spatial or inter-strata redistribution modifier
- [`cr_mod_scale_clamp()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mod_scale_clamp.md)
  : Affine scale, shift, saturation, and clamping modifier
- [`cr_recurrence()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence.md)
  : Run a composable multi-strata recurrence pipeline with state
  resumption
- [`cr_recurrence_depletion()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_depletion.md)
  : Run a susceptible-depletion renewal recurrence
- [`cr_recurrence_simple()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_recurrence_simple.md)
  : Run a linear or coupled renewal recurrence without modifiers
- [`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md)
  : Advance a batch of particles through a shared recurrence pipeline

## Convolutions and reporting triangles

Discrete delay convolutions, lag contributions, and right truncation.

- [`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md)
  : Compose a chain of discrete delay PMFs
- [`cr_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_contributions.md)
  : Lag-by-lag convolution contributions and expected reporting
  triangles
- [`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md)
  : Discrete delay convolution and transposed adjoint convolution
- [`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md)
  : Specify a discrete lag kernel with explicit shape and time indexing
- [`cr_table_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_table_contributions.md)
  : Right-truncate an observed reporting triangle by report time

## Growth and window aggregation

Initial Euler-Lotka growth rates, profiles, and window sums.

- [`cr_growth()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_growth.md)
  : Solve the Euler-Lotka growth rate, stratum profile, and exponential
  seed
- [`cr_window_sums()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_window_sums.md)
  : Sum a time series over consecutive or custom reporting windows

## Sequential Monte Carlo and real-time nowcasting

Batched particle stepping, online SMC, and SMC2 parameter estimation.

- [`as.data.frame(`*`<cr_smc_fit>`*`)`](https://seabbs.github.io/composablerecurrences/dev/reference/as.data.frame.cr_smc_fit.md)
  : Extract tidy posterior quantile trajectories from an SMC or SMC2 fit
- [`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md)
  : Compose a chain of discrete delay PMFs
- [`cr_mixing_matrix()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_mixing_matrix.md)
  : Build a multi-strata contact or spatial mixing matrix
- [`cr_smc()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc.md)
  : Fit a real-time multi-strata renewal and reporting-triangle model
  via SMC
- [`cr_smc2()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_smc2.md)
  : Fit static hyperparameters and latent trajectories via SMC2
- [`cr_step_particles()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_step_particles.md)
  : Advance a batch of particles through a shared recurrence pipeline
- [`cr_update()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_update.md)
  : Online real-time update of a fitted SMC or SMC2 model with new
  observations
- [`print(`*`<cr_smc_fit>`*`)`](https://seabbs.github.io/composablerecurrences/dev/reference/print.cr_smc_fit.md)
  : Print a concise diagnostic overview of an SMC or SMC2 fit
- [`summary(`*`<cr_smc_fit>`*`)`](https://seabbs.github.io/composablerecurrences/dev/reference/summary.cr_smc_fit.md)
  : Summarise posterior hyperparameters and terminal trajectories

## Library diagnostics

Shared library status and ABI inspection.

- [`cr_abi_version()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_abi_version.md)
  :

  Query the loaded `libcomposablerecurrences` ABI version

- [`cr_has_lib()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_has_lib.md)
  :

  Check whether the `libcomposablerecurrences` runtime is available

- [`cr_lib_path()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_lib_path.md)
  :

  Locate the bundled or configured `libcomposablerecurrences` shared
  library
