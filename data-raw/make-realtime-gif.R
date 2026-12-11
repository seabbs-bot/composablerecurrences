library(composablerecurrences)
library(dplyr)
library(ggplot2)
library(magick)
library(ragg)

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
  gi = gi,
  r0 = rt_true[, 1],
  coupling = mix,
  initial_infections = 45,
  n_history = length(gi)
)$history

sim <- cr_recurrence_depletion(
  gi = gi,
  rt = rt_true,
  population = pop,
  history = seed,
  coupling = mix
)
tri_exp <- cr_contributions(
  sim$values,
  kernel = delay,
  stop = n_days + length(delay) - 1L,
  indexing = "primary"
)
obs_full <- array(
  rnbinom(length(tri_exp), mu = as.double(tri_exp), size = 15),
  dim = dim(tri_exp)
)
eventual_l1 <- apply(obs_full[1, , days, drop = FALSE], 3L, sum)

steps <- seq(14L, n_days, by = 2L)
frame_dir <- tempfile("cr_gif_frames_")
dir.create(frame_dir, recursive = TRUE)
frame_paths <- character(length(steps))

for (idx in seq_along(steps)) {
  t_now <- steps[idx]
  tri_now <- cr_table_contributions(obs_full, stop = t_now)
  fit_now <- cr_smc2(
    observations = tri_now,
    gi = gi,
    delay = delay,
    obs_type = "triangle",
    n_particles = 256L,
    max_particles = 512L,
    min_accept_rate = 0.2,
    n_param_particles = 32L,
    n_rejuvenate = 2L,
    prior_lower = c(0.00, 0.02, 0.90, 2.0),
    prior_upper = c(0.08, 0.18, 1.00, 50.0),
    mixing = mix,
    population = pop,
    r0 = c(1.55, 1.25),
    history = seed,
    nowcast_draws = 120L
  )

  nc_df <- as.data.frame(
    fit_now,
    variable = "nowcast",
    probs = c(0.05, 0.5, 0.95)
  ) |>
    filter(stratum == 1L) |>
    mutate(
      partial = as.double(apply(tri_now[1, , , drop = FALSE], 3L, sum, na.rm = TRUE)),
      eventual = eventual_l1[time],
      panel = "Daily cases by onset (Location 1: partial, eventual, nowcast)"
    )

  rt_df <- as.data.frame(
    fit_now,
    variable = "rt",
    probs = c(0.05, 0.5, 0.95)
  ) |>
    filter(stratum == 1L) |>
    mutate(
      truth = rt_true[1, time],
      panel = "Effective reproduction number R_t (Location 1)"
    )

  p <- ggplot() +
    geom_col(
      data = nc_df,
      aes(x = time, y = partial, fill = "Partial reports"),
      alpha = 0.78,
      width = 0.78
    ) +
    geom_ribbon(
      data = nc_df,
      aes(x = time, ymin = q5, ymax = q95, fill = "Nowcast (90% CrI)"),
      alpha = 0.24
    ) +
    geom_line(
      data = nc_df,
      aes(x = time, y = q50, colour = "Nowcast (90% CrI)"),
      linewidth = 1.0
    ) +
    geom_line(
      data = nc_df,
      aes(x = time, y = eventual, colour = "Eventual total"),
      linewidth = 0.85,
      linetype = "dashed"
    ) +
    geom_ribbon(
      data = rt_df,
      aes(x = time, ymin = q5, ymax = q95, fill = "Posterior R_t (90% CrI)"),
      alpha = 0.24
    ) +
    geom_line(
      data = rt_df,
      aes(x = time, y = q50, colour = "Posterior R_t (90% CrI)"),
      linewidth = 1.0
    ) +
    geom_line(
      data = rt_df,
      aes(x = time, y = truth, colour = "True R_t"),
      linewidth = 0.9,
      linetype = "dashed"
    ) +
    geom_hline(
      data = data.frame(
        panel = "Effective reproduction number R_t (Location 1)",
        y = 1.0,
        stringsAsFactors = FALSE
      ),
      aes(yintercept = y),
      linetype = "dotted",
      colour = "grey45"
    ) +
    geom_vline(xintercept = t_now, linetype = "dashed", colour = "grey45") +
    facet_wrap(~panel, scales = "free_y", ncol = 1L) +
    scale_x_continuous(limits = c(0.5, n_days + 0.5), breaks = seq(5, 30, 5)) +
    scale_colour_manual(
      values = c(
        "Nowcast (90% CrI)" = "#1b6ca8",
        "Posterior R_t (90% CrI)" = "#1b6ca8",
        "Eventual total" = "#1f2937",
        "True R_t" = "#d95f02"
      ),
      name = NULL
    ) +
    scale_fill_manual(
      values = c(
        "Partial reports" = "#cbd5e1",
        "Nowcast (90% CrI)" = "#1b6ca8",
        "Posterior R_t (90% CrI)" = "#1b6ca8"
      ),
      guide = "none"
    ) +
    labs(
      title = sprintf(
        "Real-time Negative Binomial SMC2 nowcast: assessment day %d",
        t_now
      ),
      subtitle = paste(
        "Inference taster (cr_smc2):",
        "joint R_t, overdispersion, and right-truncated nowcasting"
      ),
      x = "Day",
      y = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "top",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", hjust = 0),
      plot.background = element_rect(fill = "white", colour = NA)
    )

  frame_path <- file.path(frame_dir, sprintf("frame_%02d.png", idx))
  agg_png(frame_path, width = 1440, height = 960, res = 200)
  print(p)
  dev.off()
  frame_paths[idx] <- frame_path
}

frames <- image_read(frame_paths) |>
  image_quantize(max = 256, dither = FALSE)
anim <- image_animate(frames, fps = 2, dispose = "previous", optimize = TRUE)
image_write(anim, path = "man/figures/realtime-smc2.gif")
file.copy(frame_paths[length(frame_paths)], "/tmp/gif_frame_check.png", overwrite = TRUE)
unlink(frame_dir, recursive = TRUE)
cat(
  "Wrote man/figures/realtime-smc2.gif (",
  file.info("man/figures/realtime-smc2.gif")$size,
  " bytes)\n",
  sep = ""
)
