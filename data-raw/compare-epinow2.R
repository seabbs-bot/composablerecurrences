library(composablerecurrences)
library(EpiNow2)
library(dplyr)

set.seed(202604)
gi <- c(0.15, 0.45, 0.25, 0.15)
delay <- c(0.10, 0.30, 0.30, 0.20, 0.10)
n_days <- 42L
t_split <- 35L
days <- seq_len(n_days)
dates <- seq.Date(as.Date("2025-01-01"), by = "day", length.out = n_days)

rt_true <- 1.45 - 0.60 * pmin(pmax((days - 18) / 8, 0), 1)
seed <- cr_growth(
  gi = gi,
  r0 = rt_true[1L],
  initial_infections = 45,
  n_history = length(gi)
)$history
inf_true <- cr_recurrence_simple(gi = gi, rt = rt_true, history = seed)
exp_cases <- cr_convolve(inf_true, kernel = delay, history = seed)
cases <- rnbinom(length(exp_cases), mu = exp_cases, size = 15)

# 1. cr_smc() on days 1..35 followed by online cr_update() on days 36..42
t0_smc <- proc.time()[["elapsed"]]
fit_smc_35 <- cr_smc(
  observations = cases[1:t_split],
  gi = gi,
  delay = delay,
  obs_type = "cases",
  n_particles = 500L,
  sigma_local = 0.08,
  phi = 0.98,
  r0 = 1.45,
  history = seed,
  nowcast_draws = 0L
)
t_smc_init <- proc.time()[["elapsed"]] - t0_smc

t0_upd <- proc.time()[["elapsed"]]
fit_smc_42 <- cr_update(fit_smc_35, cases[(t_split + 1L):n_days])
t_smc_upd <- proc.time()[["elapsed"]] - t0_upd

# 2. cr_smc2() on days 1..42 (jointly estimates sigma_global, sigma_local, phi, dispersion)
t0_smc2 <- proc.time()[["elapsed"]]
fit_smc2_42 <- cr_smc2(
  observations = cases,
  gi = gi,
  delay = delay,
  obs_type = "cases",
  n_particles = 160L,
  max_particles = 320L,
  min_accept_rate = 0.2,
  n_param_particles = 32L,
  n_rejuvenate = 2L,
  prior_lower = c(0.00, 0.01, 0.88, 2.0),
  prior_upper = c(0.06, 0.16, 1.00, 50.0),
  r0 = 1.45,
  history = seed,
  nowcast_draws = 0L
)
t_smc2 <- proc.time()[["elapsed"]] - t0_smc2

# 3. EpiNow2 via cmdstanr on days 1..35 and refit on days 1..42
obs_epinow_35 <- data.frame(
  date = dates[1:t_split],
  confirm = as.integer(cases[1:t_split])
)
obs_epinow_42 <- data.frame(
  date = dates,
  confirm = as.integer(cases)
)

epinow_run <- function(df) {
  return(estimate_infections(
    data = df,
    generation_time = generation_time_opts(
      dist = NonParametric(pmf = c(0, gi))
    ),
    delays = delay_opts(dist = NonParametric(pmf = delay)),
    rt = rt_opts(prior = LogNormal(mean = 1.45, sd = 0.3)),
    obs = obs_opts(family = "negbin", week_effect = FALSE),
    stan = stan_opts(
      samples = 1000L,
      warmup = 250L,
      chains = 4L,
      cores = 4L,
      backend = "cmdstanr"
    ),
    forecast = forecast_opts(horizon = 0L),
    verbose = FALSE
  ))
}

t0_en_35 <- proc.time()[["elapsed"]]
fit_en_35 <- epinow_run(obs_epinow_35)
t_en_35 <- proc.time()[["elapsed"]] - t0_en_35

t0_en_42 <- proc.time()[["elapsed"]]
fit_en_42 <- epinow_run(obs_epinow_42)
t_en_42 <- proc.time()[["elapsed"]] - t0_en_42

en_rt <- summary(fit_en_42, type = "parameters", params = "R") |>
  as.data.frame() |>
  filter(date %in% dates) |>
  mutate(time = match(date, dates), method = "EpiNow2 (HMC)") |>
  select(time, method, q5 = lower_90, q50 = median, q95 = upper_90)

en_rep <- summary(fit_en_42, type = "parameters", params = "reported_cases") |>
  as.data.frame() |>
  filter(date %in% dates) |>
  mutate(time = match(date, dates), method = "EpiNow2 (HMC)") |>
  select(time, method, q5 = lower_90, q50 = median, q95 = upper_90)

smc_rt <- as.data.frame(
  fit_smc_42,
  variable = "rt",
  probs = c(0.05, 0.5, 0.95)
) |>
  mutate(method = "cr_smc() + cr_update()") |>
  select(time, method, q5, q50, q95)

smc_rep <- as.data.frame(
  fit_smc_42,
  variable = "expected_reports",
  probs = c(0.05, 0.5, 0.95)
) |>
  mutate(method = "cr_smc() + cr_update()") |>
  select(time, method, q5, q50, q95)

smc2_rt <- as.data.frame(
  fit_smc2_42,
  variable = "rt",
  probs = c(0.05, 0.5, 0.95)
) |>
  mutate(method = "cr_smc2()") |>
  select(time, method, q5, q50, q95)

smc2_rep <- as.data.frame(
  fit_smc2_42,
  variable = "expected_reports",
  probs = c(0.05, 0.5, 0.95)
) |>
  mutate(method = "cr_smc2()") |>
  select(time, method, q5, q50, q95)

timings <- data.frame(
  method = c(
    "cr_smc() + cr_update()",
    "cr_smc2()",
    "EpiNow2::estimate_infections() (4 chains, CmdStan)"
  ),
  initial_35d_s = c(t_smc_init, NA_real_, t_en_35),
  update_to_42d_s = c(t_smc_upd, NA_real_, t_en_42),
  full_42d_s = c(t_smc_init + t_smc_upd, t_smc2, t_en_42),
  stringsAsFactors = FALSE
)

out <- list(
  timings = timings,
  rt_df = bind_rows(smc_rt, smc2_rt, en_rt),
  cases_df = bind_rows(smc_rep, smc2_rep, en_rep),
  obs_df = data.frame(
    time = days,
    cases = cases,
    expected_true = exp_cases,
    rt_true = rt_true
  ),
  smc2_theta = summary(fit_smc2_42)$theta,
  meta = list(
    n_days = n_days,
    t_split = t_split,
    epinow2_version = as.character(packageVersion("EpiNow2")),
    cmdstan_version = as.character(cmdstanr::cmdstan_version()),
    platform = paste(R.version$platform, R.version$arch, sep = " / "),
    r_version = R.version.string
  )
)

dir.create("inst/extdata", recursive = TRUE, showWarnings = FALSE)
saveRDS(out, "inst/extdata/epinow2-comparison.rds")
print(timings)
print(out$smc2_theta)
cat("Saved inst/extdata/epinow2-comparison.rds (",
    file.info("inst/extdata/epinow2-comparison.rds")$size,
    " bytes)\n",
    sep = "")
