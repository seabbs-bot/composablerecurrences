#include "cr_loader.h"
#include <string.h>

static const double *opt_real(SEXP x) {
  return (x == R_NilValue) ? NULL : REAL(x);
}

static double *opt_real_mut(SEXP x) {
  return (x == R_NilValue) ? NULL : REAL(x);
}

static const int32_t *opt_int(SEXP x) {
  return (x == R_NilValue) ? NULL : (const int32_t *)INTEGER(x);
}

void cr_parse_kernel(SEXP s_kernel, cr_kernel_t *out) {
  memset(out, 0, sizeof(*out));
  out->kind = INTEGER(VECTOR_ELT(s_kernel, 0))[0];
  out->n_lags = INTEGER(VECTOR_ELT(s_kernel, 1))[0];
  out->n_times = INTEGER(VECTOR_ELT(s_kernel, 2))[0];
  out->per_stratum = INTEGER(VECTOR_ELT(s_kernel, 3))[0];
  out->data = opt_real(VECTOR_ELT(s_kernel, 4));
}

void cr_parse_coupling(SEXP s_coup, cr_coupling_t *out) {
  memset(out, 0, sizeof(*out));
  if (s_coup == R_NilValue) {
    out->kind = CR_COUPLING_IDENTITY;
    return;
  }
  out->kind = INTEGER(VECTOR_ELT(s_coup, 0))[0];
  out->n_times = INTEGER(VECTOR_ELT(s_coup, 1))[0];
  out->nnz = INTEGER(VECTOR_ELT(s_coup, 2))[0];
  out->data = opt_real(VECTOR_ELT(s_coup, 3));
  out->colptr = opt_int(VECTOR_ELT(s_coup, 4));
  out->rowind = opt_int(VECTOR_ELT(s_coup, 5));
}

int cr_parse_param(SEXP s_param, cr_param_t *out) {
  memset(out, 0, sizeof(*out));
  if (s_param == R_NilValue) {
    return 0;
  }
  out->kind = INTEGER(VECTOR_ELT(s_param, 0))[0];
  out->value = REAL(VECTOR_ELT(s_param, 1))[0];
  out->data = opt_real(VECTOR_ELT(s_param, 2));
  return 1;
}

int32_t cr_parse_modifiers(SEXP s_mods, cr_modifier_t **mods_out) {
  if (s_mods == R_NilValue || Rf_length(s_mods) == 0) {
    *mods_out = NULL;
    return 0;
  }
  int32_t n = (int32_t)Rf_length(s_mods);
  cr_modifier_t *mods = (cr_modifier_t *)R_alloc((size_t)n, sizeof(*mods));
  memset(mods, 0, (size_t)n * sizeof(*mods));
  for (int32_t i = 0; i < n; ++i) {
    SEXP m = VECTOR_ELT(s_mods, i);
    cr_modifier_t *dst = &mods[i];
    dst->kind = INTEGER(VECTOR_ELT(m, 0))[0];
    dst->n_pools = INTEGER(VECTOR_ELT(m, 1))[0];
    dst->draw_form = INTEGER(VECTOR_ELT(m, 2))[0];
    dst->into_pool = INTEGER(VECTOR_ELT(m, 3))[0];
    dst->queue_overflow = INTEGER(VECTOR_ELT(m, 4))[0];
    dst->n_groups = INTEGER(VECTOR_ELT(m, 5))[0];
    dst->is_kernel = INTEGER(VECTOR_ELT(m, 6))[0];
    dst->form_param = REAL(VECTOR_ELT(m, 7))[0];
    cr_parse_param(VECTOR_ELT(m, 8), &dst->param1);
    cr_parse_param(VECTOR_ELT(m, 9), &dst->param2);
    dst->clamp_lo = REAL(VECTOR_ELT(m, 10))[0];
    dst->clamp_hi = REAL(VECTOR_ELT(m, 11))[0];
    dst->weights = opt_real(VECTOR_ELT(m, 12));
    dst->init_pools = opt_real(VECTOR_ELT(m, 13));
    dst->matrix = opt_real(VECTOR_ELT(m, 14));

    SEXP s_flows = VECTOR_ELT(m, 15);
    int32_t nf = (s_flows == R_NilValue) ? 0 : (int32_t)Rf_length(s_flows);
    dst->n_flows = nf;
    if (nf > 0) {
      cr_flow_t *fl = (cr_flow_t *)R_alloc((size_t)nf, sizeof(*fl));
      memset(fl, 0, (size_t)nf * sizeof(*fl));
      for (int32_t j = 0; j < nf; ++j) {
        SEXP f = VECTOR_ELT(s_flows, j);
        fl[j].from_pool = INTEGER(VECTOR_ELT(f, 0))[0];
        fl[j].to_pool = INTEGER(VECTOR_ELT(f, 1))[0];
        fl[j].form = INTEGER(VECTOR_ELT(f, 2))[0];
        fl[j].kappa = REAL(VECTOR_ELT(f, 3))[0];
        cr_parse_param(VECTOR_ELT(f, 4), &fl[j].demand);
      }
      dst->flows = fl;
    }
    dst->group_offsets = opt_int(VECTOR_ELT(m, 16));
    dst->group_strata = opt_int(VECTOR_ELT(m, 17));
  }
  *mods_out = mods;
  return n;
}

SEXP c_cr_recurrence_sizes(SEXP s_kernel, SEXP s_mods, SEXP s_strata) {
  const cr_api_table_t *api = cr_require_api();
  cr_kernel_t k;
  cr_parse_kernel(s_kernel, &k);
  cr_modifier_t *mods = NULL;
  int32_t n_mods = cr_parse_modifiers(s_mods, &mods);
  int32_t S = INTEGER(s_strata)[0];
  int32_t state_len = 0;
  int32_t trace_rows = 0;
  int32_t st = api->recurrence_sizes(
      &state_len, &trace_rows, &k, n_mods, mods, S
  );
  cr_check_status(st, "cr_recurrence_sizes");
  SEXP ans = PROTECT(Rf_allocVector(INTSXP, 2));
  INTEGER(ans)[0] = state_len;
  INTEGER(ans)[1] = trace_rows;
  UNPROTECT(1);
  return ans;
}

SEXP c_cr_recurrence_run(
    SEXP s_kernel, SEXP s_coup, SEXP s_mods, SEXP s_gain, SEXP s_add,
    SEXP s_hist, SEXP s_nhist, SEXP s_state_in, SEXP s_start,
    SEXP s_strata, SEXP s_times, SEXP s_want_state, SEXP s_want_pressure,
    SEXP s_trace_rows
) {
  const cr_api_table_t *api = cr_require_api();
  cr_kernel_t k;
  cr_coupling_t coup;
  cr_param_t gain, add;
  cr_modifier_t *mods = NULL;
  cr_parse_kernel(s_kernel, &k);
  cr_parse_coupling(s_coup, &coup);
  int32_t n_mods = cr_parse_modifiers(s_mods, &mods);
  int has_gain = cr_parse_param(s_gain, &gain);
  int has_add = cr_parse_param(s_add, &add);
  int32_t S = INTEGER(s_strata)[0];
  int32_t T = INTEGER(s_times)[0];
  int32_t start_t = INTEGER(s_start)[0];
  int32_t n_hist = INTEGER(s_nhist)[0];
  int want_state = INTEGER(s_want_state)[0];
  int want_pressure = LOGICAL(s_want_pressure)[0];
  int32_t trace_rows = INTEGER(s_trace_rows)[0];

  int nprot = 0;
  SEXP s_out = PROTECT(Rf_allocMatrix(REALSXP, S, T));
  ++nprot;
  SEXP s_st_out = R_NilValue;
  if (want_state > 0) {
    s_st_out = PROTECT(Rf_allocVector(REALSXP, want_state));
    ++nprot;
  }
  SEXP s_pr_out = R_NilValue;
  if (want_pressure) {
    s_pr_out = PROTECT(Rf_allocMatrix(REALSXP, S, T));
    ++nprot;
  }
  SEXP s_tr_out = R_NilValue;
  if (trace_rows > 0) {
    s_tr_out = PROTECT(Rf_allocMatrix(REALSXP, trace_rows, T));
    ++nprot;
  }

  int32_t st = api->recurrence_run(
      REAL(s_out), opt_real_mut(s_st_out), opt_real_mut(s_pr_out),
      opt_real_mut(s_tr_out),
      &k, &coup, n_mods, mods, has_gain ? &gain : NULL, has_add ? &add : NULL,
      opt_real(s_hist), n_hist, opt_real(s_state_in), start_t, S, T
  );
  cr_check_status(st, "cr_recurrence_run");

  const char *nms[] = {"values", "state", "pressure", "trace", ""};
  SEXP res = PROTECT(Rf_mkNamed(VECSXP, nms));
  ++nprot;
  SET_VECTOR_ELT(res, 0, s_out);
  SET_VECTOR_ELT(res, 1, s_st_out);
  SET_VECTOR_ELT(res, 2, s_pr_out);
  SET_VECTOR_ELT(res, 3, s_tr_out);
  UNPROTECT(nprot);
  return res;
}

SEXP c_cr_step_particles(
    SEXP s_kernel, SEXP s_coup, SEXP s_mods, SEXP s_gain, SEXP s_add,
    SEXP s_hist, SEXP s_nhist, SEXP s_hist_per_p, SEXP s_state_in,
    SEXP s_start, SEXP s_strata, SEXP s_times, SEXP s_particles,
    SEXP s_state_len, SEXP s_want_state, SEXP s_want_pressure,
    SEXP s_trace_rows
) {
  const cr_api_table_t *api = cr_require_api();
  cr_kernel_t k;
  cr_coupling_t coup;
  cr_param_t gain, add;
  cr_modifier_t *mods = NULL;
  cr_parse_kernel(s_kernel, &k);
  cr_parse_coupling(s_coup, &coup);
  int32_t n_mods = cr_parse_modifiers(s_mods, &mods);
  int has_gain = cr_parse_param(s_gain, &gain);
  int has_add = cr_parse_param(s_add, &add);

  int32_t S = INTEGER(s_strata)[0];
  int32_t T = INTEGER(s_times)[0];
  int32_t P = INTEGER(s_particles)[0];
  int32_t state_len = INTEGER(s_state_len)[0];
  int want_state = LOGICAL(s_want_state)[0];
  int want_pressure = LOGICAL(s_want_pressure)[0];
  int32_t trace_rows = INTEGER(s_trace_rows)[0];

  int nprot = 0;
  SEXP s_out = PROTECT(Rf_alloc3DArray(REALSXP, S, T, P));
  ++nprot;
  SEXP s_st_out = R_NilValue;
  if (want_state) {
    s_st_out = PROTECT(Rf_allocMatrix(REALSXP, state_len, P));
    ++nprot;
  }
  SEXP s_pr_out = R_NilValue;
  if (want_pressure) {
    s_pr_out = PROTECT(Rf_alloc3DArray(REALSXP, S, T, P));
    ++nprot;
  }
  SEXP s_tr_out = R_NilValue;
  if (trace_rows > 0) {
    s_tr_out = PROTECT(Rf_alloc3DArray(REALSXP, trace_rows, T, P));
    ++nprot;
  }

  int32_t st = api->step_particles(
      REAL(s_out), opt_real_mut(s_st_out), opt_real_mut(s_pr_out),
      opt_real_mut(s_tr_out),
      &k, &coup, n_mods, mods, has_gain ? &gain : NULL, has_add ? &add : NULL,
      opt_real(s_hist), INTEGER(s_nhist)[0], LOGICAL(s_hist_per_p)[0],
      opt_real(s_state_in), INTEGER(s_start)[0], S, T, P
  );
  cr_check_status(st, "cr_recurrence_step_particles");

  const char *nms[] = {"values", "state", "pressure", "trace", ""};
  SEXP res = PROTECT(Rf_mkNamed(VECSXP, nms));
  ++nprot;
  SET_VECTOR_ELT(res, 0, s_out);
  SET_VECTOR_ELT(res, 1, s_st_out);
  SET_VECTOR_ELT(res, 2, s_pr_out);
  SET_VECTOR_ELT(res, 3, s_tr_out);
  UNPROTECT(nprot);
  return res;
}

SEXP c_cr_recurrence_simple(
    SEXP s_gi, SEXP s_coup, SEXP s_r, SEXP s_add, SEXP s_hist,
    SEXP s_nhist, SEXP s_strata, SEXP s_times
) {
  const cr_api_table_t *api = cr_require_api();
  int32_t S = INTEGER(s_strata)[0];
  int32_t T = INTEGER(s_times)[0];
  SEXP s_out = PROTECT(Rf_allocMatrix(REALSXP, S, T));
  int32_t st = api->recurrence_simple(
      REAL(s_out), REAL(s_gi), (int32_t)Rf_length(s_gi), opt_real(s_coup),
      REAL(s_r), opt_real(s_add), opt_real(s_hist), INTEGER(s_nhist)[0], S, T
  );
  cr_check_status(st, "cr_recurrence_simple");
  UNPROTECT(1);
  return s_out;
}

SEXP c_cr_recurrence_depletion(
    SEXP s_gi, SEXP s_coup, SEXP s_pop, SEXP s_pop_ps, SEXP s_form,
    SEXP s_fparam, SEXP s_r, SEXP s_add, SEXP s_hist, SEXP s_nhist,
    SEXP s_strata, SEXP s_times
) {
  const cr_api_table_t *api = cr_require_api();
  int32_t S = INTEGER(s_strata)[0];
  int32_t T = INTEGER(s_times)[0];
  SEXP s_out = PROTECT(Rf_allocMatrix(REALSXP, S, T));
  SEXP s_pool = PROTECT(Rf_allocVector(REALSXP, S));
  int32_t st = api->recurrence_depletion(
      REAL(s_out), REAL(s_pool), REAL(s_gi), (int32_t)Rf_length(s_gi),
      opt_real(s_coup), REAL(s_pop), LOGICAL(s_pop_ps)[0], INTEGER(s_form)[0],
      REAL(s_fparam)[0], REAL(s_r), opt_real(s_add), opt_real(s_hist),
      INTEGER(s_nhist)[0], S, T
  );
  cr_check_status(st, "cr_recurrence_depletion");
  const char *nms[] = {"values", "final_pool", ""};
  SEXP res = PROTECT(Rf_mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(res, 0, s_out);
  SET_VECTOR_ELT(res, 1, s_pool);
  UNPROTECT(3);
  return res;
}

SEXP c_cr_convolve(
    SEXP s_input, SEXP s_kernel, SEXP s_gain, SEXP s_hist, SEXP s_nhist,
    SEXP s_start, SEXP s_strata, SEXP s_times, SEXP s_transpose
) {
  const cr_api_table_t *api = cr_require_api();
  cr_kernel_t k;
  cr_param_t gain;
  cr_parse_kernel(s_kernel, &k);
  int has_gain = cr_parse_param(s_gain, &gain);
  int32_t S = INTEGER(s_strata)[0];
  int32_t T = INTEGER(s_times)[0];
  SEXP s_out = PROTECT(Rf_allocMatrix(REALSXP, S, T));
  int32_t st = api->convolve(
      REAL(s_out), REAL(s_input), &k, has_gain ? &gain : NULL,
      opt_real(s_hist), INTEGER(s_nhist)[0], INTEGER(s_start)[0], S, T,
      LOGICAL(s_transpose)[0]
  );
  cr_check_status(st, "cr_convolve");
  UNPROTECT(1);
  return s_out;
}

SEXP c_cr_contributions(
    SEXP s_input, SEXP s_nin, SEXP s_kernel, SEXP s_gain, SEXP s_hist,
    SEXP s_nhist, SEXP s_start, SEXP s_stop, SEXP s_strata, SEXP s_primary
) {
  const cr_api_table_t *api = cr_require_api();
  cr_kernel_t k;
  cr_param_t gain;
  cr_parse_kernel(s_kernel, &k);
  int has_gain = cr_parse_param(s_gain, &gain);
  int32_t S = INTEGER(s_strata)[0];
  int32_t n_in = INTEGER(s_nin)[0];
  int32_t start_t = INTEGER(s_start)[0];
  int32_t stop_t = INTEGER(s_stop)[0];
  int pri = LOGICAL(s_primary)[0];
  int32_t last_col = pri ? ((stop_t < n_in) ? stop_t : n_in) : stop_t;
  int32_t n_cols = last_col - start_t + 1;
  SEXP s_out = PROTECT(Rf_alloc3DArray(REALSXP, S, k.n_lags, n_cols));
  int32_t st = api->contributions(
      REAL(s_out), REAL(s_input), n_in, &k, has_gain ? &gain : NULL,
      opt_real(s_hist), INTEGER(s_nhist)[0], start_t, stop_t, S, pri
  );
  cr_check_status(st, "cr_contributions");
  UNPROTECT(1);
  return s_out;
}

SEXP c_cr_table_contributions(
    SEXP s_table, SEXP s_nlags, SEXP s_nin, SEXP s_start, SEXP s_stop,
    SEXP s_strata
) {
  const cr_api_table_t *api = cr_require_api();
  int32_t S = INTEGER(s_strata)[0];
  int32_t L = INTEGER(s_nlags)[0];
  int32_t n_in = INTEGER(s_nin)[0];
  int32_t start_t = INTEGER(s_start)[0];
  int32_t stop_t = INTEGER(s_stop)[0];
  int32_t last_col = (stop_t < n_in) ? stop_t : n_in;
  int32_t n_cols = last_col - start_t + 1;
  SEXP s_out = PROTECT(Rf_alloc3DArray(REALSXP, S, L, n_cols));
  int32_t st = api->table_contributions(
      REAL(s_out), REAL(s_table), L, n_in, start_t, stop_t, S
  );
  cr_check_status(st, "cr_table_contributions");
  UNPROTECT(1);
  return s_out;
}

SEXP c_cr_window_sums(
    SEXP s_input, SEXP s_firsts, SEXP s_ends, SEXP s_nwin, SEXP s_strata,
    SEXP s_times
) {
  const cr_api_table_t *api = cr_require_api();
  int32_t S = INTEGER(s_strata)[0];
  int32_t W = INTEGER(s_nwin)[0];
  SEXP s_out = PROTECT(Rf_allocMatrix(REALSXP, S, W));
  int32_t st = api->window_sums(
      REAL(s_out), REAL(s_input), opt_int(s_firsts), opt_int(s_ends), W, S,
      INTEGER(s_times)[0]
  );
  cr_check_status(st, "cr_window_sums");
  UNPROTECT(1);
  return s_out;
}

SEXP c_cr_growth(
    SEXP s_gi, SEXP s_coup, SEXP s_gain, SEXP s_scale, SEXP s_nhist,
    SEXP s_strata
) {
  const cr_api_table_t *api = cr_require_api();
  int32_t S = INTEGER(s_strata)[0];
  int32_t n_hist = INTEGER(s_nhist)[0];
  int has_coup = (s_coup != R_NilValue);
  int nprot = 0;
  SEXP s_rate = PROTECT(Rf_allocVector(REALSXP, has_coup ? 1 : S));
  ++nprot;
  SEXP s_prof = R_NilValue;
  if (has_coup) {
    s_prof = PROTECT(Rf_allocVector(REALSXP, S));
    ++nprot;
  } else if (S == 1) {
    s_prof = PROTECT(Rf_ScalarReal(1.0));
    ++nprot;
  }
  SEXP s_hist = R_NilValue;
  if (n_hist > 0) {
    s_hist = PROTECT(Rf_allocMatrix(REALSXP, S, n_hist));
    ++nprot;
  }
  int32_t st = api->growth(
      REAL(s_rate), has_coup ? REAL(s_prof) : NULL, opt_real_mut(s_hist),
      REAL(s_gi), (int32_t)Rf_length(s_gi), opt_real(s_coup),
      opt_real(s_gain), REAL(s_scale)[0], n_hist, S
  );
  cr_check_status(st, "cr_growth");
  const char *nms[] = {"rate", "profile", "history", ""};
  SEXP res = PROTECT(Rf_mkNamed(VECSXP, nms));
  ++nprot;
  SET_VECTOR_ELT(res, 0, s_rate);
  SET_VECTOR_ELT(res, 1, s_prof);
  SET_VECTOR_ELT(res, 2, s_hist);
  UNPROTECT(nprot);
  return res;
}
