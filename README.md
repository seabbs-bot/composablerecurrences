
<!-- README.md is generated from README.Rmd. Please edit that file -->

# composablerecurrences

<!-- badges: start -->

[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental) [![R-CMD-check](https://github.com/seabbs-bot/composablerecurrences/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/seabbs-bot/composablerecurrences/actions/workflows/R-CMD-check.yaml) <!-- badges: end -->

`composablerecurrences` provides discrete-time renewal equations, susceptible depletion, multi-strata mixing, delay convolutions, right-truncated reporting triangles, and real-time sequential Monte Carlo (SMC and SMC2) inference in R. It wraps the compiled `libcomposablerecurrences` C shared library from [`ComposableRecurrences.jl`](https://composablerecurrences.epiaware.org) and stages the prebuilt runtime automatically during package installation, so no Julia installation or post-install setup step is needed.

## Installation

Install the development version from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("seabbs-bot/composablerecurrences")
```

Once available on R-universe, binary builds can be installed directly with `install.packages()`:

``` r
install.packages(
  "composablerecurrences",
  repos = c("https://seabbs-bot.r-universe.dev", "https://cloud.r-project.org")
)
```

## Quick start

``` r
library(composablerecurrences)

set.seed(42)
gi <- c(0.25, 0.5, 0.25)
delay <- c(0.3, 0.4, 0.2, 0.1)
mix <- cr_mixing_matrix(2L, mixing = "assortative", epsilon = 0.1)

rt_true <- rbind(c(rep(1.4, 12), rep(0.85, 12)), rep(1.05, 24))
seed <- cr_growth(
  gi = gi,
  r0 = c(1.4, 1.05),
  coupling = mix,
  initial_infections = 50,
  n_history = 3L
)
infections <- cr_recurrence_simple(
  gi = gi,
  rt = rt_true,
  history = seed$history,
  coupling = mix
)

# Right-truncated reporting triangle observed at day 24
exp_tri <- cr_contributions(
  infections,
  kernel = delay,
  stop = 24L,
  indexing = "primary"
)
obs_tri <- array(rpois(length(exp_tri), as.double(exp_tri)), dim = dim(exp_tri))

# Joint multi-strata R_t filtering and right-truncated nowcasting
fit <- cr_smc(
  observations = obs_tri,
  gi = gi,
  delay = delay,
  obs_type = "triangle",
  n_particles = 400L,
  mixing = mix,
  sigma_local = 0.1,
  r0 = c(1.3, 1.0),
  nowcast_draws = 100L
)
fit
<cr_smc_fit> 2 strata x 24 time steps (reporting triangle, 400 particles)
  Marginal log-likelihood: -528.14 | Min/median ESS: 6.1 / 106.5
tail(as.data.frame(fit, variable = "nowcast"), 4)
   stratum time variable  mean    q5 q50   q95
45       1   23  nowcast 84.55 76.95  84 93.05
46       2   23  nowcast 73.76 66.00  74 81.00
47       1   24  nowcast 75.24 62.90  75 90.00
48       2   24  nowcast 76.12 59.95  76 96.05
```

## Contributing

Contributions and issue reports are welcome via [GitHub Issues](https://github.com/seabbs-bot/composablerecurrences/issues) following the [epinowcast contributing guide](https://github.com/epinowcast/.github/blob/main/CONTRIBUTING.md) and [code of conduct](https://github.com/epinowcast/.github/blob/main/CODE_OF_CONDUCT.md).
