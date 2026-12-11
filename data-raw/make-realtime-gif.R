library(composablerecurrences)
library(dplyr)
library(ggplot2)
library(magick)

set.seed(2026)
gi <- c(0.15, 0.45, 0.25, 0.15)
delay <- c(0.10, 0.30, 0.30, 0.20, 0.10)
mix <- cr_mixing_matrix(2L, mixing = "assortative", epsilon = 0.08)
pop <- c(40000, 25000)

n_days <- 30L
days <- seq_len(n_days)
rt_true <- rbind(
  1.55 - 0.70 * pmin(pmax((days - 12) / 7, 0), 1),
  1.25 - 0.30 * pmin(pmax((days - 15) / 6, 0), 1)
)
seed <- cr_growth(
  gi = gi, r0 = rt_true[, 1], coupling = mix,
  initial_infections = 45, n_history = length(gi)
)$history

sim <- cr_recurrence_depletion(
  gi = gi, rt = rt_true, population = pop, history = seed, coupling = mix
)
exp_cases <- cr_convolve(sim$values, kernel = delay, history = seed)
obs_cases <- matrix(
  rpois(length(exp_cases), as.double(exp_cases)),
  nrow = 2
)

fit_cur <- cr_smc2(
  observations = obs_cases[, 1:12],
  gi = gi,
  delay = delay,
  obs_type = "cases",
  n_particles = 180L,
  n_param_particles = 24L,
  n_rejuvenate = 2L,
  prior_lower = c(0.00, 0.02, 0.90, 0.0),
  prior_upper = c(0.08, 0.18, 1.00, 0.0),
  mixing = mix,
  population = pop,
  r0 = c(1.5, 1.25),
  history = seed,
  nowcast_draws = 0L
)

steps <- seq(12L, 30L, by = 2L)

img <- image_graph(width = 760, height = 500, res = 110)

for (idx in seq_along(steps)) {
  t_now <- steps[idx]
  if (idx > 1L) {
    t_prev <- steps[idx - 1L]
    fit_cur <- cr_update(
      fit_cur, obs_cases[, (t_prev + 1L):t_now, drop = FALSE]
    )
  } else {
    t_prev <- 0L
  }
  fit_fc <- cr_update(fit_cur, matrix(NA_real_, nrow = 2L, ncol = 3L))

  rep_df <- as.data.frame(fit_fc, variable = "expected_reports") |>
    filter(stratum == 1L) |>
    mutate(
      phase = ifelse(time <= t_now, "Online fit", "3-day forecast"),
      panel = "Daily case reports (Location 1)"
    )

  rt_df <- as.data.frame(fit_fc, variable = "rt") |>
    filter(stratum == 1L, time <= t_now) |>
    mutate(phase = "Posterior R_t", panel = "Effective reproduction number")

  obs_df <- data.frame(
    time = seq_len(t_now),
    count = obs_cases[1, seq_len(t_now)],
    status = ifelse(
      seq_len(t_now) > t_prev & t_prev > 0L, "New batch", "Earlier"
    ),
    panel = "Daily case reports (Location 1)",
    stringsAsFactors = FALSE
  )

  p <- ggplot() +
    geom_ribbon(
      data = filter(rep_df, time <= t_now),
      aes(x = time, ymin = q5, ymax = q95, fill = "Online fit (90% CrI)"),
      alpha = 0.22
    ) +
    geom_ribbon(
      data = filter(rep_df, time >= t_now),
      aes(x = time, ymin = q5, ymax = q95, fill = "3-day forecast (90% CrI)"),
      alpha = 0.26
    ) +
    geom_line(
      data = filter(rep_df, time <= t_now),
      aes(x = time, y = q50, colour = "Online fit (90% CrI)"),
      linewidth = 0.9
    ) +
    geom_line(
      data = filter(rep_df, time >= t_now),
      aes(x = time, y = q50, colour = "3-day forecast (90% CrI)"),
      linewidth = 0.9, linetype = "dashed"
    ) +
    geom_point(
      data = filter(obs_df, status == "Earlier"),
      aes(x = time, y = count), colour = "grey35", size = 1.6
    ) +
    geom_point(
      data = filter(obs_df, status == "New batch"),
      aes(x = time, y = count), colour = "#d95f02", size = 2.1
    ) +
    geom_ribbon(
      data = rt_df,
      aes(x = time, ymin = q5, ymax = q95),
      fill = "#1b6ca8", alpha = 0.22
    ) +
    geom_line(
      data = rt_df, aes(x = time, y = q50),
      colour = "#1b6ca8", linewidth = 0.9
    ) +
    geom_hline(
      data = data.frame(
        panel = "Effective reproduction number", y = 1,
        stringsAsFactors = FALSE
      ),
      aes(yintercept = y), linetype = "dotted", colour = "grey45"
    ) +
    geom_vline(xintercept = t_now, linetype = "dashed", colour = "grey45") +
    facet_wrap(~panel, scales = "free_y", ncol = 1L) +
    scale_x_continuous(limits = c(1, n_days + 3L), breaks = seq(5, 30, 5)) +
    scale_colour_manual(
      values = c(
        "Online fit (90% CrI)" = "#1b6ca8",
        "3-day forecast (90% CrI)" = "#2a9d8f"
      ),
      name = NULL
    ) +
    scale_fill_manual(
      values = c(
        "Online fit (90% CrI)" = "#1b6ca8",
        "3-day forecast (90% CrI)" = "#2a9d8f"
      ),
      name = NULL
    ) +
    labs(
      title = sprintf(
        "Online SMC2 updating: assessment day %d", t_now
      ),
      subtitle = paste(
        "Initialise once with cr_smc2();",
        "step forward sequentially with cr_update()"
      ),
      x = "Day", y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "top",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", hjust = 0)
    )
  print(p)
}

dev.off()
anim <- image_animate(img, fps = 2, dispose = "previous")
image_write(anim, path = "man/figures/realtime-smc2.gif")
cat(
  "Wrote man/figures/realtime-smc2.gif (",
  file.info("man/figures/realtime-smc2.gif")$size,
  " bytes)\n",
  sep = ""
)
