# composablerecurrences

R interface and real-time sequential Monte Carlo (SMC and SMC2) engine
for `libcomposablerecurrences`, built to `epinowcast` and `EpiAware`
standards.

## Development commands

Use `task` (via `Taskfile.yml`):

- `task document` regenerates `man/` and `NAMESPACE`.
- `task lint` runs `lintr::lint_package()` (must produce zero lints).
- `task spell` runs
  [`spelling::spell_check_package()`](https://docs.ropensci.org/spelling/reference/spell_check_package.html)
  (`en-GB`).
- `task test` runs the `testthat` 3rd edition suite.
- `task check` runs
  `rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), error_on = "warning")`.

## Architecture

- `src/Makevars` and `src/Makevars.win` invoke `tools/configure.R` to
  stage the prebuilt `libcomposablerecurrences` bundle into
  `R_PACKAGE_DIR/crlib/` during `R CMD INSTALL`. Users can run
  [`library(composablerecurrences)`](https://seabbs-bot.github.io/composablerecurrences/)
  immediately with no post-install step or Julia installation.
- `src/composablerecurrences.h` defines the C99 ABI
  (`CR_ABI_VERSION = 1`).
- `src/cr_loader.c` provides a process-lifetime dynamic loader (`dlopen`
  on Unix, `LoadLibraryExW` on Windows) resolving all 11 `cr_*`
  entrypoints on R’s main thread.
- `src/cr_wrappers.c` handles `.Call` marshalling for recurrences,
  modifiers, batched particles, convolutions, right-truncated reporting
  triangles, window sums, and Euler-Lotka growth.
- `src/cr_smc.c` implements C-level bootstrap SMC and SMC2 with
  multi-strata mixing, global and local `log R_t` innovations, optional
  susceptible depletion, diagonal right-truncated reporting-triangle
  likelihoods, systematic resampling, PMMH rejuvenation, and posterior
  predictive nowcasts.

## Standards

- UK English (`en-GB`) across documentation, comments, and messages.
- Maximum 80 characters per code line in `R/` and `src/`.
- One sentence per line in Markdown and R Markdown files, under 35 words
  per sentence, with direct prose and no filler terms.
