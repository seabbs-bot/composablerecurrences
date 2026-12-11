test_that("ABI and input constructors validate arguments without C runtime", {
  expect_type(cr_lib_path(), "character")
  expect_type(cr_has_lib(), "logical")

  k_fix <- cr_kernel(c(0.2, 0.5, 0.3))
  expect_s3_class(k_fix, "cr_kernel")
  expect_error(cr_kernel(matrix(1, 2, 2)), "1D numeric vector")

  fl <- cr_flow(1L, 2L, demand = 0.05, form = "share")
  expect_s3_class(fl, "cr_flow")
  expect_error(cr_flow(1L, 1L, demand = 0.1), "distinct pools")

  dep <- cr_mod_depletion(population = 1000, form = "hazard")
  expect_s3_class(dep, "cr_mod_depletion")
  expect_error(
    cr_mod_depletion(population = 1000, form = "hazard", form_param = 0),
    "strictly positive"
  )

  alloc <- cr_mod_allocate(list(c(1L, 2L), 3L), totals = c(10, 20))
  expect_s3_class(alloc, "cr_mod_allocate")
  expect_error(
    cr_mod_allocate(list(c(1L, 2L), c(2L, 3L)), totals = c(10, 20)),
    "disjoint"
  )

  clamp <- cr_mod_scale_clamp(scale = 1.0, lower = 0, upper = 10)
  expect_s3_class(clamp, "cr_mod_scale_clamp")
  expect_error(cr_mod_scale_clamp(lower = 5, upper = 2), "must not exceed")

  mix <- cr_mixing_matrix(3L, mixing = "assortative", epsilon = 0.3)
  expect_identical(dim(mix), c(3L, 3L))
  expect_equal(colSums(mix), rep(1.0, 3L), tolerance = 1e-12)
})

test_that("recurrence, depletion, state resumption, and particle batch match", {
  skip_if_no_cr_lib()
  expect_identical(cr_abi_version(), 1L)

  gi <- c(0.3, 0.5, 0.2)
  h1 <- c(4, 6, 8)
  rt1 <- rep(1.25, 10L)
  y1 <- cr_recurrence_simple(gi, rt = rt1, history = h1)
  expect_length(y1, 10L)
  expect_equal(
    y1[1L],
    1.25 * (0.3 * 8 + 0.5 * 6 + 0.2 * 4),
    tolerance = 1e-12
  )

  dep_res <- cr_recurrence_depletion(
    gi = gi,
    rt = rep(1.8, 15L),
    population = 500,
    history = h1,
    form = "hazard"
  )
  expect_equal(
    sum(dep_res$values) + dep_res$final_pool[1L],
    500,
    tolerance = 1e-9
  )

  K <- cr_mixing_matrix(2L, mixing = "assortative", epsilon = 0.2)
  h2 <- matrix(c(5, 8, 6, 9, 7, 10), nrow = 2L, ncol = 3L)
  rt2 <- matrix(1.3, nrow = 2L, ncol = 12L)
  m_dep <- cr_mod_depletion(
    population = c(1000, 1500),
    form = "hazard",
    n_pools = 2L,
    weights = c(1.0, 0.2),
    init_pools = matrix(c(900, 1300, 100, 200), nrow = 2L, ncol = 2L),
    flows = list(cr_flow(1L, 2L, demand = 0.02, form = "share"))
  )
  m_move <- cr_mod_redistribute(
    matrix(c(0.95, 0.05, 0.05, 0.95), nrow = 2L)
  )
  m_fb <- cr_mod_recent_exp(weights = c(0.6, 0.4), coeff = -0.002)

  full_run <- cr_recurrence(
    kernel = gi,
    gain = rt2,
    history = h2,
    coupling = K,
    modifiers = list(m_fb, m_dep, m_move),
    return_state = TRUE,
    return_pressure = TRUE,
    return_trace = TRUE
  )
  part1 <- cr_recurrence(
    kernel = gi,
    gain = rt2[, 1:5],
    history = h2,
    coupling = K,
    modifiers = list(m_fb, m_dep, m_move),
    return_state = TRUE
  )
  part2 <- cr_recurrence(
    kernel = gi,
    gain = rt2,
    state = part1$state,
    coupling = K,
    modifiers = list(m_fb, m_dep, m_move),
    start = 6L,
    n_times = 7L,
    return_state = TRUE
  )
  expect_equal(
    cbind(part1$values, part2$values),
    full_run$values,
    tolerance = 1e-11
  )
  expect_equal(part2$state, full_run$state, tolerance = 1e-11)

  if (requireNamespace("Matrix", quietly = TRUE)) {
    K_sp <- Matrix::Matrix(K, sparse = TRUE)
    sp_run <- cr_recurrence(
      kernel = gi,
      gain = rt2,
      history = h2,
      coupling = K_sp,
      modifiers = list(m_fb, m_dep, m_move)
    )
    expect_equal(sp_run$values, full_run$values, tolerance = 1e-11)
  }

  # Batched particle stepper matches individual particle runs
  P <- 6L
  rt_p <- matrix(seq(0.9, 1.5, length.out = 2L * P), nrow = 2L, ncol = P)
  b1 <- cr_step_particles(
    kernel = gi,
    gain = rt_p,
    history = h2,
    coupling = K,
    modifiers = list(m_dep),
    n_strata = 2L,
    n_times = 1L,
    n_particles = P
  )
  b2 <- cr_step_particles(
    kernel = gi,
    gain = rt_p * 1.05,
    state = b1$state,
    coupling = K,
    modifiers = list(m_dep),
    start = 2L,
    n_strata = 2L,
    n_times = 1L,
    n_particles = P
  )
  for (p in seq_len(P)) {
    rp <- cbind(rt_p[, p], rt_p[, p] * 1.05)
    single <- cr_recurrence(
      kernel = gi,
      gain = rp,
      history = h2,
      coupling = K,
      modifiers = list(m_dep)
    )
    expect_equal(b1$values[, 1L, p], single$values[, 1L], tolerance = 1e-12)
    expect_equal(b2$values[, 1L, p], single$values[, 2L], tolerance = 1e-12)
  }
})

test_that("convolve, contributions, table cut, window sums, and growth match", {
  skip_if_no_cr_lib()

  x <- c(10, 14, 19, 25, 31, 28)
  w <- c(0.25, 0.5, 0.25)
  y_fwd <- cr_convolve(x, w)
  v <- c(1.2, 0.7, 1.5, 0.9, 1.1, 0.4)
  y_adj <- cr_convolve(v, w, transpose = TRUE)
  expect_equal(sum(v * y_fwd), sum(x * y_adj), tolerance = 1e-12)

  tri_sec <- cr_contributions(x, w, indexing = "secondary")
  expect_equal(colSums(tri_sec), y_fwd, tolerance = 1e-12)

  tri_trunc <- cr_contributions(x, w, stop = 6L, indexing = "primary")
  tri_full <- cr_contributions(x, w, stop = 8L, indexing = "primary")
  tri_cut <- cr_table_contributions(tri_full, stop = 6L)
  expect_equal(tri_cut, tri_trunc, tolerance = 1e-12)
  expect_equal(tri_trunc[2L, 6L], 0.0, tolerance = 1e-12)
  expect_equal(tri_trunc[3L, 6L], 0.0, tolerance = 1e-12)
  expect_equal(tri_full[3L, 6L], x[6L] * w[3L], tolerance = 1e-12)

  ws <- cr_window_sums(x, ends = c(3L, 6L))
  expect_equal(ws, c(sum(x[1:3]), sum(x[4:6])), tolerance = 1e-12)

  K2 <- matrix(c(0.85, 0.15, 0.2, 0.8), nrow = 2L)
  gr <- cr_growth(
    gi = c(0.3, 0.5, 0.2),
    r0 = c(1.5, 1.1),
    coupling = K2,
    initial_infections = 50,
    n_history = 3L
  )
  expect_equal(sum(gr$profile), 1.0, tolerance = 1e-12)
  nxt <- cr_recurrence_simple(
    gi = c(0.3, 0.5, 0.2),
    rt = matrix(c(1.5, 1.1), nrow = 2L, ncol = 1L),
    history = gr$history,
    coupling = K2
  )
  expect_equal(
    nxt[, 1L],
    50 * gr$profile * exp(gr$rate),
    tolerance = 1e-8
  )

  # Uncoupled multi-strata cr_growth returns per-stratum rates without overflow
  gr_ind <- cr_growth(
    gi = c(0.3, 0.5, 0.2),
    r0 = c(1.5, 0.8),
    coupling = NULL,
    initial_infections = 20,
    n_history = 3L
  )
  expect_length(gr_ind$rate, 2L)
  expect_gt(gr_ind$rate[1L], 0.0)
  expect_lt(gr_ind$rate[2L], 0.0)
  expect_null(gr_ind$profile)
  expect_identical(dim(gr_ind$history), c(2L, 3L))

  # Ambiguous 2D kernel matrix requires explicit cr_kernel() disambiguation
  x2 <- matrix(1, nrow = 2L, ncol = 3L)
  amb_k <- matrix(0.5, nrow = 2L, ncol = 3L)
  expect_error(cr_convolve(x2, amb_k), "Ambiguous 2D")
  expect_identical(
    dim(cr_convolve(x2, cr_kernel(amb_k, per_stratum = TRUE))),
    c(2L, 3L)
  )
})
