#include "cr_loader.h"
#include <Rmath.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  const cr_api_table_t *api;
  cr_kernel_t gi_kernel;
  cr_coupling_t coupling;
  cr_modifier_t *mods;
  int32_t n_mods;
  int32_t state_len;
  int32_t S;
  int32_t T;
  int32_t P;
  int32_t L_delay;
  int32_t start_time;
  int32_t n_init_hist;
  int32_t n_delay_tail;
  int obs_mode;             /* 0 = aggregated S x T, 1 = triangle S x L_d x N */
  const double *obs_cases;  /* S x T */
  const double *obs_tri;    /* S x L_d x (n_delay_tail + T) */
  const double *delay_w;    /* S x L_d */
  const double *rho;        /* length S */
  const double *imports;    /* NULL or S x (start_time + T - 1) */
  const double *init_hist;  /* NULL or S x n_init_hist */
  const double *init_state; /* NULL or state_len x P */
  const double *init_lrt;   /* NULL or S x P */
  const double *init_dtail; /* NULL or S x n_delay_tail x P */
  const double *mu_log_r;   /* length S */
  double ess_thresh;
} cr_pf_spec_t;

static double obs_loglik(double y, double mu, double disp) {
  if (ISNA(y) || ISNAN(y)) {
    return 0.0;
  }
  double m = (mu > 1e-12) ? mu : 1e-12;
  if (disp <= 0.0) {
    return dpois(y, m, 1);
  }
  return dnbinom_mu(y, disp, m, 1);
}

static double obs_draw(double mu, double disp) {
  if (mu <= 0.0) {
    return 0.0;
  }
  if (disp <= 0.0) {
    return rpois(mu);
  }
  return rnbinom_mu(disp, mu);
}

static void systematic_resample(
    int32_t P, const double *w, int32_t *anc
) {
  double u0 = unif_rand() / (double)P;
  double csum = w[0];
  int32_t j = 0;
  for (int32_t i = 0; i < P; ++i) {
    double u = u0 + (double)i / (double)P;
    while (u > csum && j < P - 1) {
      ++j;
      csum += w[j];
    }
    anc[i] = j;
  }
}

/* Run inner particle filter for fixed (sigma_global, sigma_local, phi, disp).
   When record_out == 0 (PMMH likelihood evaluation inside SMC2), skips
   trajectory buffers and returns marginal log-likelihood directly. */
static double cr_pf_eval(
    const cr_pf_spec_t *sp,
    double sigma_global,
    double sigma_local,
    double phi,
    double disp,
    double init_sd,
    double *state_cur,  /* state_len * P */
    double *state_tmp,  /* state_len * P */
    double *lrt_cur,    /* S * P */
    double *lrt_tmp,    /* S * P */
    double *rt_step,    /* S * P */
    double *y_step,     /* S * P */
    double *inf_buf,    /* S * (n_delay_tail + T) * P */
    double *inf_tmp,    /* S * (n_delay_tail + T) * P */
    double *log_w,      /* P */
    double *norm_w,     /* P */
    int32_t *anc_step,  /* P */
    int32_t *anc_mat,   /* NULL or P * T */
    double *lrt_all,    /* NULL or S * T * P */
    double *ess_out,    /* NULL or T */
    int record_out
) {
  const int32_t S = sp->S;
  const int32_t T = sp->T;
  const int32_t P = sp->P;
  const int32_t L_d = sp->L_delay;
  const int32_t st_len = sp->state_len;
  const int32_t tail_len = sp->n_delay_tail;
  const int32_t tot_len = tail_len + T;
  const size_t sp_bytes = (size_t)S * sizeof(double);
  const size_t st_bytes = (size_t)st_len * sizeof(double);
  const size_t ib_stride = (size_t)S * (size_t)tot_len;

  memset(inf_buf, 0, ib_stride * (size_t)P * sizeof(double));
  if (record_out) {
    if (lrt_all != NULL) {
      memset(lrt_all, 0, (size_t)S * (size_t)T * (size_t)P * sizeof(double));
    }
    if (ess_out != NULL) {
      memset(ess_out, 0, (size_t)T * sizeof(double));
    }
    if (anc_mat != NULL) {
      for (int32_t t = 0; t < T; ++t) {
        for (int32_t p = 0; p < P; ++p) {
          anc_mat[p + P * t] = p;
        }
      }
    }
  }

  if (sp->init_dtail != NULL && tail_len > 0) {
    for (int32_t p = 0; p < P; ++p) {
      memcpy(
          inf_buf + (size_t)p * ib_stride,
          sp->init_dtail + (size_t)p * (size_t)S * (size_t)tail_len,
          (size_t)S * (size_t)tail_len * sizeof(double)
      );
    }
  } else if (sp->init_hist != NULL && tail_len > 0) {
    int32_t copy_n = (tail_len < sp->n_init_hist) ? tail_len : sp->n_init_hist;
    int32_t src_off = sp->n_init_hist - copy_n;
    int32_t dst_off = tail_len - copy_n;
    for (int32_t p = 0; p < P; ++p) {
      memcpy(
          inf_buf + (size_t)p * ib_stride + (size_t)dst_off * (size_t)S,
          sp->init_hist + (size_t)src_off * (size_t)S,
          (size_t)S * (size_t)copy_n * sizeof(double)
      );
    }
  }

  int have_state = (sp->init_state != NULL);
  if (have_state) {
    memcpy(state_cur, sp->init_state, st_bytes * (size_t)P);
  }
  if (sp->init_lrt != NULL) {
    memcpy(lrt_cur, sp->init_lrt, sp_bytes * (size_t)P);
  } else {
    for (int32_t p = 0; p < P; ++p) {
      double g0 = (init_sd > 0.0) ? init_sd * norm_rand() : 0.0;
      for (int32_t k = 0; k < S; ++k) {
        double l0 = (sigma_local > 0.0) ? sigma_local * norm_rand() : 0.0;
        lrt_cur[k + S * p] = sp->mu_log_r[k] + g0 + l0;
      }
    }
  }

  for (int32_t p = 0; p < P; ++p) {
    log_w[p] = 0.0;
    norm_w[p] = 1.0 / (double)P;
  }

  double total_ll = 0.0;
  int weights_dirty = 0;
  for (int32_t t = 0; t < T; ++t) {
    int32_t t_abs = sp->start_time + t;
    for (int32_t p = 0; p < P; ++p) {
      double eta = (sigma_global > 0.0) ? sigma_global * norm_rand() : 0.0;
      for (int32_t k = 0; k < S; ++k) {
        double eps = (sigma_local > 0.0) ? sigma_local * norm_rand() : 0.0;
        double prev = lrt_cur[k + S * p];
        double mu_k = sp->mu_log_r[k];
        double nxt = mu_k + phi * (prev - mu_k) + eta + eps;
        if (nxt > 4.0) nxt = 4.0;
        if (nxt < -4.0) nxt = -4.0;
        lrt_cur[k + S * p] = nxt;
        rt_step[k + S * p] = exp(nxt);
      }
    }

    cr_param_t p_gain = cr_param_particle_strata(rt_step);
    cr_param_t p_add;
    const cr_param_t *add_ptr = NULL;
    if (sp->imports != NULL) {
      p_add = cr_param_strata_time(sp->imports);
      add_ptr = &p_add;
    }
    int32_t st = sp->api->step_particles(
        y_step, state_cur, NULL, NULL,
        &sp->gi_kernel, &sp->coupling, sp->n_mods, sp->mods,
        &p_gain, add_ptr,
        have_state ? NULL : sp->init_hist,
        have_state ? 0 : sp->n_init_hist,
        0,
        have_state ? state_cur : NULL,
        t_abs, S, 1, P
    );
    if (st != CR_OK) {
      return R_NegInf;
    }
    have_state = 1;

    int32_t cur_slot = tail_len + t;
    for (int32_t p = 0; p < P; ++p) {
      double *ib_p = inf_buf + (size_t)p * ib_stride;
      for (int32_t k = 0; k < S; ++k) {
        double yv = y_step[k + S * p];
        ib_p[k + S * cur_slot] = yv;
        if (record_out && lrt_all != NULL) {
          lrt_all[k + S * (t + T * p)] = lrt_cur[k + S * p];
        }
      }
    }

    double max_lw = R_NegInf;
    int any_obs = 0;
    for (int32_t p = 0; p < P; ++p) {
      const double *ib_p = inf_buf + (size_t)p * ib_stride;
      double ll_p = 0.0;
      if (sp->obs_mode == 0) {
        for (int32_t k = 0; k < S; ++k) {
          double y_obs = sp->obs_cases[k + S * t];
          if (!ISNA(y_obs) && !ISNAN(y_obs)) {
            any_obs = 1;
            double mu = 0.0;
            int32_t d_max = (L_d - 1 < cur_slot) ? (L_d - 1) : cur_slot;
            for (int32_t d = 0; d <= d_max; ++d) {
              double w_kd = sp->delay_w[k + S * d];
              mu += w_kd * ib_p[k + S * (cur_slot - d)];
            }
            ll_p += obs_loglik(y_obs, sp->rho[k] * mu, disp);
          }
        }
      } else {
        /* Reporting-triangle diagonal newly observed at time cur_slot:
           cells (k, d, s) with s + d == cur_slot (0-based). */
        int32_t d_max = (L_d - 1 < cur_slot) ? (L_d - 1) : cur_slot;
        for (int32_t d = 0; d <= d_max; ++d) {
          int32_t s_col = cur_slot - d;
          for (int32_t k = 0; k < S; ++k) {
            size_t tri_idx =
                (size_t)k + (size_t)S * ((size_t)d + (size_t)L_d * s_col);
            double y_obs = sp->obs_tri[tri_idx];
            if (!ISNA(y_obs) && !ISNAN(y_obs)) {
              any_obs = 1;
              double w_kd = sp->delay_w[k + S * d];
              double mu = sp->rho[k] * w_kd * ib_p[k + S * s_col];
              ll_p += obs_loglik(y_obs, mu, disp);
            }
          }
        }
      }
      log_w[p] += ll_p;
      if (log_w[p] > max_lw) {
        max_lw = log_w[p];
      }
    }

    if (!R_FINITE(max_lw)) {
      return R_NegInf;
    }

    double sum_exp = 0.0;
    for (int32_t p = 0; p < P; ++p) {
      double ew = R_FINITE(log_w[p]) ? exp(log_w[p] - max_lw) : 0.0;
      norm_w[p] = ew;
      sum_exp += ew;
    }
    if (!(sum_exp > 0.0) || !R_FINITE(sum_exp)) {
      return R_NegInf;
    }

    if (any_obs) {
      total_ll += max_lw + log(sum_exp / (double)P);
      weights_dirty = 1;
    }

    double sum_sq = 0.0;
    for (int32_t p = 0; p < P; ++p) {
      norm_w[p] /= sum_exp;
      sum_sq += norm_w[p] * norm_w[p];
    }
    double ess = 1.0 / sum_sq;
    if (record_out && ess_out != NULL) {
      ess_out[t] = ess;
    }

    int do_resamp =
        (any_obs && ess < sp->ess_thresh * (double)P) ||
        (t == T - 1 && weights_dirty);
    if (do_resamp) {
      systematic_resample(P, norm_w, anc_step);
      for (int32_t p = 0; p < P; ++p) {
        int32_t a = anc_step[p];
        memcpy(
            state_tmp + (size_t)p * (size_t)st_len,
            state_cur + (size_t)a * (size_t)st_len,
            st_bytes
        );
        memcpy(
            lrt_tmp + (size_t)p * (size_t)S,
            lrt_cur + (size_t)a * (size_t)S,
            sp_bytes
        );
        memcpy(
            inf_tmp + (size_t)p * ib_stride,
            inf_buf + (size_t)a * ib_stride,
            (size_t)S * (size_t)(cur_slot + 1) * sizeof(double)
        );
        log_w[p] = 0.0;
        norm_w[p] = 1.0 / (double)P;
        if (record_out && anc_mat != NULL) {
          anc_mat[p + P * t] = a;
        }
      }
      memcpy(state_cur, state_tmp, st_bytes * (size_t)P);
      memcpy(lrt_cur, lrt_tmp, sp_bytes * (size_t)P);
      memcpy(inf_buf, inf_tmp, ib_stride * (size_t)P * sizeof(double));
      weights_dirty = 0;
    } else {
      if (record_out && anc_mat != NULL) {
        for (int32_t p = 0; p < P; ++p) {
          anc_mat[p + P * t] = p;
        }
      }
      if (any_obs) {
        for (int32_t p = 0; p < P; ++p) {
          log_w[p] =
              (norm_w[p] > 0.0) ? log(norm_w[p] * (double)P) : R_NegInf;
        }
      }
    }
  }
  return total_ll;
}

static void parse_pf_spec(SEXP s_cfg, cr_pf_spec_t *sp) {
  memset(sp, 0, sizeof(*sp));
  sp->api = cr_require_api();
  cr_parse_kernel(VECTOR_ELT(s_cfg, 0), &sp->gi_kernel);
  cr_parse_coupling(VECTOR_ELT(s_cfg, 1), &sp->coupling);
  sp->n_mods = cr_parse_modifiers(VECTOR_ELT(s_cfg, 2), &sp->mods);
  sp->S = INTEGER(VECTOR_ELT(s_cfg, 3))[0];
  sp->T = INTEGER(VECTOR_ELT(s_cfg, 4))[0];
  sp->P = INTEGER(VECTOR_ELT(s_cfg, 5))[0];
  sp->L_delay = INTEGER(VECTOR_ELT(s_cfg, 6))[0];
  sp->start_time = INTEGER(VECTOR_ELT(s_cfg, 7))[0];
  sp->n_init_hist = INTEGER(VECTOR_ELT(s_cfg, 8))[0];
  sp->n_delay_tail = INTEGER(VECTOR_ELT(s_cfg, 9))[0];
  sp->obs_mode = INTEGER(VECTOR_ELT(s_cfg, 10))[0];

  SEXP s_oc = VECTOR_ELT(s_cfg, 11);
  SEXP s_ot = VECTOR_ELT(s_cfg, 12);
  sp->obs_cases = (s_oc == R_NilValue) ? NULL : REAL(s_oc);
  sp->obs_tri = (s_ot == R_NilValue) ? NULL : REAL(s_ot);
  sp->delay_w = REAL(VECTOR_ELT(s_cfg, 13));
  sp->rho = REAL(VECTOR_ELT(s_cfg, 14));
  SEXP s_imp = VECTOR_ELT(s_cfg, 15);
  sp->imports = (s_imp == R_NilValue) ? NULL : REAL(s_imp);
  SEXP s_ih = VECTOR_ELT(s_cfg, 16);
  sp->init_hist = (s_ih == R_NilValue) ? NULL : REAL(s_ih);
  SEXP s_is = VECTOR_ELT(s_cfg, 17);
  sp->init_state = (s_is == R_NilValue) ? NULL : REAL(s_is);
  SEXP s_il = VECTOR_ELT(s_cfg, 18);
  sp->init_lrt = (s_il == R_NilValue) ? NULL : REAL(s_il);
  SEXP s_id = VECTOR_ELT(s_cfg, 19);
  sp->init_dtail = (s_id == R_NilValue) ? NULL : REAL(s_id);
  sp->mu_log_r = REAL(VECTOR_ELT(s_cfg, 20));
  sp->ess_thresh = REAL(VECTOR_ELT(s_cfg, 21))[0];

  int32_t tr_rows = 0;
  int32_t st = sp->api->recurrence_sizes(
      &sp->state_len, &tr_rows, &sp->gi_kernel, sp->n_mods, sp->mods, sp->S
  );
  cr_check_status(st, "cr_recurrence_sizes");
}

static void trace_pf_slice(
    const cr_pf_spec_t *sp,
    int32_t p_lo,
    int32_t p_hi,
    const double *inf_buf,
    const double *lrt_all,
    const int32_t *anc_mat,
    double *rt_out,
    double *inf_out,
    double *rep_out
) {
  const int32_t S = sp->S;
  const int32_t T = sp->T;
  const int32_t P = sp->P;
  const int32_t L_d = sp->L_delay;
  const int32_t tail_len = sp->n_delay_tail;
  const size_t ib_stride = (size_t)S * (size_t)(tail_len + T);

  for (int32_t p = p_lo; p < p_hi; ++p) {
    const double *ib_p = inf_buf + (size_t)p * ib_stride;
    int32_t idx = p;
    for (int32_t t = T - 1; t >= 0; --t) {
      idx = anc_mat[idx + P * t];
      int32_t slot = tail_len + t;
      for (int32_t k = 0; k < S; ++k) {
        size_t pos = (size_t)k + (size_t)S * ((size_t)t + (size_t)T * p);
        rt_out[pos] = exp(lrt_all[k + S * (t + T * idx)]);
        inf_out[pos] = ib_p[k + S * slot];
        double mu = 0.0;
        int32_t d_max = (L_d - 1 < slot) ? (L_d - 1) : slot;
        for (int32_t d = 0; d <= d_max; ++d) {
          mu += sp->delay_w[k + S * d] * ib_p[k + S * (slot - d)];
        }
        rep_out[pos] = sp->rho[k] * mu;
      }
    }
  }
}

static SEXP build_nowcast_draws(
    const cr_pf_spec_t *sp,
    const double *disp_per_p,
    int32_t n_nowcast_draws,
    const double *inf_buf
) {
  const int32_t S = sp->S;
  const int32_t T = sp->T;
  const int32_t P = sp->P;
  const int32_t L_d = sp->L_delay;
  const int32_t tail_len = sp->n_delay_tail;
  const int32_t tot_len = tail_len + T;
  if (n_nowcast_draws <= 0 || T <= 0) {
    return R_NilValue;
  }
  const size_t ib_stride = (size_t)S * (size_t)tot_len;
  int32_t D = (n_nowcast_draws < P) ? n_nowcast_draws : P;
  SEXP s_nowcast = PROTECT(Rf_alloc3DArray(REALSXP, S, T, D));
  double *nc_out = REAL(s_nowcast);
  double *tri_exp = (double *)R_alloc(
      (size_t)S * (size_t)L_d * (size_t)tot_len, sizeof(double)
  );
  cr_kernel_t k_del = {CR_KERNEL_FIXED, L_d, 0, 1, sp->delay_w};
  cr_param_t p_rho = cr_param_per_stratum(sp->rho);
  int32_t full_stop = tot_len + L_d - 1;

  for (int32_t m = 0; m < D; ++m) {
    int32_t p = (int32_t)((double)m * (double)P / (double)D);
    double disp_p = disp_per_p[p];
    const double *ib_p = inf_buf + (size_t)p * ib_stride;
    int32_t st = sp->api->contributions(
        tri_exp, ib_p, tot_len, &k_del, &p_rho, NULL, 0,
        1, full_stop, S, 1
    );
    if (st != CR_OK) {
      PutRNGstate();
      UNPROTECT(1);
      cr_check_status(st, "cr_contributions (nowcast)");
    }
    for (int32_t t = 0; t < T; ++t) {
      int32_t s_col = tail_len + t;
      for (int32_t k = 0; k < S; ++k) {
        double tot_ks = 0.0;
        for (int32_t d = 0; d < L_d; ++d) {
          size_t tidx =
              (size_t)k + (size_t)S * ((size_t)d + (size_t)L_d * s_col);
          double mu_cell = tri_exp[tidx];
          if (sp->obs_mode == 1 && (s_col + d < tot_len)) {
            double y_obs = sp->obs_tri[tidx];
            if (!ISNA(y_obs) && !ISNAN(y_obs)) {
              tot_ks += y_obs;
            } else {
              tot_ks += obs_draw(mu_cell, disp_p);
            }
          } else {
            tot_ks += obs_draw(mu_cell, disp_p);
          }
        }
        nc_out[k + S * (t + T * m)] = tot_ks;
      }
    }
  }
  UNPROTECT(1);
  return s_nowcast;
}

static SEXP pack_pf_result(
    const cr_pf_spec_t *sp,
    double log_lik,
    SEXP s_rt_draws,
    SEXP s_inf_draws,
    SEXP s_rep_draws,
    SEXP s_nowcast,
    const double *state_cur,
    const double *lrt_cur,
    const double *inf_buf,
    const double *ess_vec
) {
  const int32_t S = sp->S;
  const int32_t T = sp->T;
  const int32_t P = sp->P;
  const int32_t L_d = sp->L_delay;
  const int32_t tot_len = sp->n_delay_tail + T;
  const size_t ib_stride = (size_t)S * (size_t)tot_len;

  int nprot = 0;
  SEXP s_state_out = PROTECT(Rf_allocMatrix(REALSXP, sp->state_len, P));
  ++nprot;
  SEXP s_lrt_out = PROTECT(Rf_allocMatrix(REALSXP, S, P));
  ++nprot;
  int32_t keep_tail = (L_d - 1 < tot_len) ? (L_d - 1) : tot_len;
  SEXP s_dtail_out = R_NilValue;
  if (keep_tail > 0) {
    s_dtail_out = PROTECT(Rf_alloc3DArray(REALSXP, S, keep_tail, P));
    ++nprot;
  }
  SEXP s_ess = PROTECT(Rf_allocVector(REALSXP, T));
  ++nprot;
  SEXP s_ll = PROTECT(Rf_ScalarReal(log_lik));
  ++nprot;

  memcpy(
      REAL(s_state_out), state_cur,
      (size_t)sp->state_len * (size_t)P * sizeof(double)
  );
  memcpy(
      REAL(s_lrt_out), lrt_cur,
      (size_t)S * (size_t)P * sizeof(double)
  );
  memcpy(REAL(s_ess), ess_vec, (size_t)T * sizeof(double));

  if (keep_tail > 0) {
    double *dt_dst = REAL(s_dtail_out);
    int32_t off = tot_len - keep_tail;
    for (int32_t p = 0; p < P; ++p) {
      memcpy(
          dt_dst + (size_t)p * (size_t)S * (size_t)keep_tail,
          inf_buf + (size_t)p * ib_stride + (size_t)off * (size_t)S,
          (size_t)S * (size_t)keep_tail * sizeof(double)
      );
    }
  }

  const char *nms[] = {
      "log_lik", "ess", "rt_draws", "infections_draws",
      "expected_reports_draws", "nowcast_draws", "final_state",
      "final_log_rt", "final_delay_tail", ""
  };
  SEXP res = PROTECT(Rf_mkNamed(VECSXP, nms));
  ++nprot;
  SET_VECTOR_ELT(res, 0, s_ll);
  SET_VECTOR_ELT(res, 1, s_ess);
  SET_VECTOR_ELT(res, 2, s_rt_draws);
  SET_VECTOR_ELT(res, 3, s_inf_draws);
  SET_VECTOR_ELT(res, 4, s_rep_draws);
  SET_VECTOR_ELT(res, 5, s_nowcast);
  SET_VECTOR_ELT(res, 6, s_state_out);
  SET_VECTOR_ELT(res, 7, s_lrt_out);
  SET_VECTOR_ELT(res, 8, s_dtail_out);
  UNPROTECT(nprot);
  return res;
}

SEXP c_cr_smc_run(SEXP s_cfg) {
  cr_pf_spec_t sp;
  parse_pf_spec(s_cfg, &sp);
  double sigma_global = REAL(VECTOR_ELT(s_cfg, 22))[0];
  double sigma_local = REAL(VECTOR_ELT(s_cfg, 23))[0];
  double phi = REAL(VECTOR_ELT(s_cfg, 24))[0];
  double disp = REAL(VECTOR_ELT(s_cfg, 25))[0];
  double init_sd = REAL(VECTOR_ELT(s_cfg, 26))[0];
  int32_t n_nc = INTEGER(VECTOR_ELT(s_cfg, 27))[0];

  int32_t S = sp.S, T = sp.T, P = sp.P;
  int32_t tot_len = sp.n_delay_tail + T;
  size_t st_n = (size_t)sp.state_len * (size_t)P;
  size_t sp_n = (size_t)S * (size_t)P;
  size_t ib_n = (size_t)S * (size_t)tot_len * (size_t)P;

  double *state_cur = (double *)R_alloc(st_n, sizeof(double));
  double *state_tmp = (double *)R_alloc(st_n, sizeof(double));
  double *lrt_cur = (double *)R_alloc(sp_n, sizeof(double));
  double *lrt_tmp = (double *)R_alloc(sp_n, sizeof(double));
  double *rt_step = (double *)R_alloc(sp_n, sizeof(double));
  double *y_step = (double *)R_alloc(sp_n, sizeof(double));
  double *inf_buf = (double *)R_alloc(ib_n, sizeof(double));
  double *inf_tmp = (double *)R_alloc(ib_n, sizeof(double));
  double *log_w = (double *)R_alloc((size_t)P, sizeof(double));
  double *norm_w = (double *)R_alloc((size_t)P, sizeof(double));
  int32_t *anc_step = (int32_t *)R_alloc((size_t)P, sizeof(int32_t));
  int32_t *anc_mat =
      (int32_t *)R_alloc((size_t)P * (size_t)T, sizeof(int32_t));
  double *lrt_all =
      (double *)R_alloc((size_t)S * (size_t)T * (size_t)P, sizeof(double));
  double *ess_vec = (double *)R_alloc((size_t)T, sizeof(double));
  double *disp_per_p = (double *)R_alloc((size_t)P, sizeof(double));
  for (int32_t p = 0; p < P; ++p) {
    disp_per_p[p] = disp;
  }

  GetRNGstate();
  double ll = cr_pf_eval(
      &sp, sigma_global, sigma_local, phi, disp, init_sd,
      state_cur, state_tmp, lrt_cur, lrt_tmp, rt_step, y_step,
      inf_buf, inf_tmp, log_w, norm_w, anc_step, anc_mat, lrt_all, ess_vec, 1
  );
  if (!R_FINITE(ll)) {
    PutRNGstate();
    Rf_error("Particle filter produced non-finite marginal likelihood");
  }

  int nprot = 0;
  SEXP s_rt = PROTECT(Rf_alloc3DArray(REALSXP, S, T, P));
  ++nprot;
  SEXP s_inf = PROTECT(Rf_alloc3DArray(REALSXP, S, T, P));
  ++nprot;
  SEXP s_rep = PROTECT(Rf_alloc3DArray(REALSXP, S, T, P));
  ++nprot;
  trace_pf_slice(
      &sp, 0, P, inf_buf, lrt_all, anc_mat,
      REAL(s_rt), REAL(s_inf), REAL(s_rep)
  );
  SEXP s_nc = PROTECT(build_nowcast_draws(&sp, disp_per_p, n_nc, inf_buf));
  ++nprot;
  PutRNGstate();

  SEXP out = pack_pf_result(
      &sp, ll, s_rt, s_inf, s_rep, s_nc, state_cur, lrt_cur, inf_buf, ess_vec
  );
  UNPROTECT(nprot);
  return out;
}

static double prior_logpdf(
    const double *th, const double *lo, const double *hi
) {
  for (int i = 0; i < 4; ++i) {
    if (th[i] < lo[i] || th[i] > hi[i]) {
      return R_NegInf;
    }
  }
  return 0.0;
}

/* Batch SMC2 / PMMH parameter + state inference over M outer particles of
   theta = (sigma_global, sigma_local, phi, dispersion). */
SEXP c_cr_smc2_run(SEXP s_cfg) {
  cr_pf_spec_t sp;
  parse_pf_spec(s_cfg, &sp);
  int32_t M = INTEGER(VECTOR_ELT(s_cfg, 22))[0];
  int32_t n_rejuv = INTEGER(VECTOR_ELT(s_cfg, 23))[0];
  const double *th_init = REAL(VECTOR_ELT(s_cfg, 24)); /* 4 x M */
  const double *th_lo = REAL(VECTOR_ELT(s_cfg, 25));   /* length 4 */
  const double *th_hi = REAL(VECTOR_ELT(s_cfg, 26));   /* length 4 */
  const double *prop_sd = REAL(VECTOR_ELT(s_cfg, 27)); /* length 4 */
  double init_sd = REAL(VECTOR_ELT(s_cfg, 28))[0];
  int32_t n_nc = INTEGER(VECTOR_ELT(s_cfg, 29))[0];
  int32_t P_max = INTEGER(VECTOR_ELT(s_cfg, 30))[0];
  double min_acc = REAL(VECTOR_ELT(s_cfg, 31))[0];
  if (P_max < sp.P) {
    P_max = sp.P;
  }

  double eff_prop[4];
  for (int j = 0; j < 4; ++j) {
    eff_prop[j] = (th_hi[j] > th_lo[j]) ? prop_sd[j] : 0.0;
  }

  int32_t S = sp.S, T = sp.T, P_cur = sp.P;
  int32_t tot_len = sp.n_delay_tail + T;
  size_t st_n_max = (size_t)sp.state_len * (size_t)P_max;
  size_t sp_n_max = (size_t)S * (size_t)P_max;
  size_t ib_stride = (size_t)S * (size_t)tot_len;
  size_t ib_n_max = ib_stride * (size_t)P_max;

  double *state_cur = (double *)R_alloc(st_n_max, sizeof(double));
  double *state_tmp = (double *)R_alloc(st_n_max, sizeof(double));
  double *lrt_cur = (double *)R_alloc(sp_n_max, sizeof(double));
  double *lrt_tmp = (double *)R_alloc(sp_n_max, sizeof(double));
  double *rt_step = (double *)R_alloc(sp_n_max, sizeof(double));
  double *y_step = (double *)R_alloc(sp_n_max, sizeof(double));
  double *inf_buf = (double *)R_alloc(ib_n_max, sizeof(double));
  double *inf_tmp = (double *)R_alloc(ib_n_max, sizeof(double));
  double *log_w = (double *)R_alloc((size_t)P_max, sizeof(double));
  double *norm_w = (double *)R_alloc((size_t)P_max, sizeof(double));
  int32_t *anc_step = (int32_t *)R_alloc((size_t)P_max, sizeof(int32_t));

  double *theta = (double *)R_alloc(4 * (size_t)M, sizeof(double));
  double *theta_tmp = (double *)R_alloc(4 * (size_t)M, sizeof(double));
  double *ll_m = (double *)R_alloc((size_t)M, sizeof(double));
  double *ll_tmp = (double *)R_alloc((size_t)M, sizeof(double));
  double *new_ll = (double *)R_alloc((size_t)M, sizeof(double));
  double *ex_lw = (double *)R_alloc((size_t)M, sizeof(double));
  double *ex_w = (double *)R_alloc((size_t)M, sizeof(double));
  double *w_m = (double *)R_alloc((size_t)M, sizeof(double));
  int32_t *anc_m = (int32_t *)R_alloc((size_t)M, sizeof(int32_t));
  memcpy(theta, th_init, 4 * (size_t)M * sizeof(double));

  GetRNGstate();
  double max_ll = R_NegInf;
  for (int32_t m = 0; m < M; ++m) {
    const double *tm = theta + 4 * m;
    double lp = prior_logpdf(tm, th_lo, th_hi);
    if (!R_FINITE(lp)) {
      ll_m[m] = R_NegInf;
      continue;
    }
    ll_m[m] = lp + cr_pf_eval(
        &sp, tm[0], tm[1], tm[2], tm[3], init_sd,
        state_cur, state_tmp, lrt_cur, lrt_tmp, rt_step, y_step,
        inf_buf, inf_tmp, log_w, norm_w, anc_step, NULL, NULL, NULL, 0
    );
    if (ll_m[m] > max_ll) {
      max_ll = ll_m[m];
    }
  }
  if (!R_FINITE(max_ll)) {
    PutRNGstate();
    Rf_error("All SMC2 parameter particles produced non-finite likelihood");
  }

  double sum_w = 0.0;
  for (int32_t m = 0; m < M; ++m) {
    w_m[m] = R_FINITE(ll_m[m]) ? exp(ll_m[m] - max_ll) : 0.0;
    sum_w += w_m[m];
  }
  double log_ev = max_ll + log(sum_w / (double)M);
  double sum_sq = 0.0;
  for (int32_t m = 0; m < M; ++m) {
    w_m[m] /= sum_w;
    sum_sq += w_m[m] * w_m[m];
  }
  double outer_ess = 1.0 / sum_sq;

  systematic_resample(M, w_m, anc_m);
  for (int32_t m = 0; m < M; ++m) {
    int32_t a = anc_m[m];
    memcpy(theta_tmp + 4 * m, theta + 4 * a, 4 * sizeof(double));
    ll_tmp[m] = ll_m[a];
  }
  memcpy(theta, theta_tmp, 4 * (size_t)M * sizeof(double));
  memcpy(ll_m, ll_tmp, (size_t)M * sizeof(double));

  int32_t n_acc = 0;
  int32_t n_prop = 0;
  int32_t n_expansions = 0;
  int any_free = 0;
  for (int j = 0; j < 4; ++j) {
    if (eff_prop[j] > 0.0) {
      any_free = 1;
    }
  }
  int32_t sweep_limit = n_rejuv;
  for (int32_t step = 0; step < sweep_limit && any_free; ++step) {
    int32_t step_acc = 0;
    int32_t step_prop = 0;
    for (int32_t m = 0; m < M; ++m) {
      double cand[4];
      for (int j = 0; j < 4; ++j) {
        cand[j] = theta[4 * m + j] +
            ((eff_prop[j] > 0.0) ? eff_prop[j] * norm_rand() : 0.0);
      }
      ++n_prop;
      ++step_prop;
      double lp = prior_logpdf(cand, th_lo, th_hi);
      if (!R_FINITE(lp)) {
        continue;
      }
      double cand_ll = lp + cr_pf_eval(
          &sp, cand[0], cand[1], cand[2], cand[3], init_sd,
          state_cur, state_tmp, lrt_cur, lrt_tmp, rt_step, y_step,
          inf_buf, inf_tmp, log_w, norm_w, anc_step, NULL, NULL, NULL, 0
      );
      if (R_FINITE(cand_ll) && log(unif_rand()) < (cand_ll - ll_m[m])) {
        memcpy(theta + 4 * m, cand, 4 * sizeof(double));
        ll_m[m] = cand_ll;
        ++n_acc;
        ++step_acc;
      }
    }
    /* Adaptive P_x expansion with exchange importance reweighting
       (Chopin, Jacob & Papaspiliopoulos 2013, Section 3.4). */
    if (step_prop > 0 && ((double)step_acc / (double)step_prop) < min_acc &&
        P_cur < P_max && n_expansions < 10) {
      int32_t P_next = (P_cur <= P_max / 2) ? (P_cur * 2) : P_max;
      sp.P = P_next;
      double max_ex = R_NegInf;
      for (int32_t m = 0; m < M; ++m) {
        const double *tm = theta + 4 * m;
        double lp = prior_logpdf(tm, th_lo, th_hi);
        if (!R_FINITE(lp)) {
          new_ll[m] = R_NegInf;
          ex_lw[m] = R_NegInf;
          continue;
        }
        double nll = lp + cr_pf_eval(
            &sp, tm[0], tm[1], tm[2], tm[3], init_sd,
            state_cur, state_tmp, lrt_cur, lrt_tmp, rt_step, y_step,
            inf_buf, inf_tmp, log_w, norm_w, anc_step, NULL, NULL, NULL, 0
        );
        new_ll[m] = nll;
        double diff =
            (R_FINITE(nll) && R_FINITE(ll_m[m])) ? (nll - ll_m[m]) : R_NegInf;
        ex_lw[m] = diff;
        if (diff > max_ex) {
          max_ex = diff;
        }
      }
      if (R_FINITE(max_ex)) {
        double sum_ex = 0.0;
        for (int32_t m = 0; m < M; ++m) {
          ex_w[m] = R_FINITE(ex_lw[m]) ? exp(ex_lw[m] - max_ex) : 0.0;
          sum_ex += ex_w[m];
        }
        if (sum_ex > 0.0 && R_FINITE(sum_ex)) {
          log_ev += max_ex + log(sum_ex / (double)M);
          double ex_sq = 0.0;
          for (int32_t m = 0; m < M; ++m) {
            ex_w[m] /= sum_ex;
            ex_sq += ex_w[m] * ex_w[m];
          }
          outer_ess = 1.0 / ex_sq;
          systematic_resample(M, ex_w, anc_m);
          for (int32_t m = 0; m < M; ++m) {
            int32_t a = anc_m[m];
            memcpy(theta_tmp + 4 * m, theta + 4 * a, 4 * sizeof(double));
            ll_tmp[m] = new_ll[a];
          }
          memcpy(theta, theta_tmp, 4 * (size_t)M * sizeof(double));
          memcpy(ll_m, ll_tmp, (size_t)M * sizeof(double));
          P_cur = P_next;
          ++n_expansions;
          if (step + 1 == sweep_limit) {
            ++sweep_limit;
          }
        } else {
          sp.P = P_cur;
        }
      } else {
        sp.P = P_cur;
      }
    }
  }

  int32_t P = P_cur;
  sp.P = P;
  size_t st_n = (size_t)sp.state_len * (size_t)P;
  size_t sp_n = (size_t)S * (size_t)P;
  size_t ib_n = ib_stride * (size_t)P;

  /* Sample latent state and nowcast trajectories across stratified posterior
     theta draws so uncertainty over hyperparameters propagates to draws. */
  int32_t K_sub = (M < 16) ? M : 16;
  if (K_sub > P) {
    K_sub = P;
  }
  int32_t *anc_mat =
      (int32_t *)R_alloc((size_t)P * (size_t)T, sizeof(int32_t));
  double *lrt_all =
      (double *)R_alloc((size_t)S * (size_t)T * (size_t)P, sizeof(double));
  double *ess_vec = (double *)R_alloc((size_t)T, sizeof(double));
  double *ess_comp = (double *)R_alloc((size_t)T, sizeof(double));
  memset(ess_comp, 0, (size_t)T * sizeof(double));

  double *state_comp = (double *)R_alloc(st_n, sizeof(double));
  double *lrt_comp = (double *)R_alloc(sp_n, sizeof(double));
  double *inf_comp = (double *)R_alloc(ib_n, sizeof(double));
  double *disp_per_p = (double *)R_alloc((size_t)P, sizeof(double));

  int nprot = 0;
  SEXP s_rt = PROTECT(Rf_alloc3DArray(REALSXP, S, T, P));
  ++nprot;
  SEXP s_inf = PROTECT(Rf_alloc3DArray(REALSXP, S, T, P));
  ++nprot;
  SEXP s_rep = PROTECT(Rf_alloc3DArray(REALSXP, S, T, P));
  ++nprot;

  double ref_ll_sum = 0.0;
  int32_t ref_ll_n = 0;
  for (int32_t g = 0; g < K_sub; ++g) {
    int32_t p_lo = (int32_t)(((int64_t)g * P) / K_sub);
    int32_t p_hi = (int32_t)(((int64_t)(g + 1) * P) / K_sub);
    if (p_lo >= p_hi) {
      continue;
    }
    int32_t m_idx = (int32_t)(((int64_t)g * M) / K_sub);
    const double *tm = theta + 4 * m_idx;
    double sub_ll = cr_pf_eval(
        &sp, tm[0], tm[1], tm[2], tm[3], init_sd,
        state_cur, state_tmp, lrt_cur, lrt_tmp, rt_step, y_step,
        inf_buf, inf_tmp, log_w, norm_w, anc_step, anc_mat, lrt_all, ess_vec, 1
    );
    if (!R_FINITE(sub_ll)) {
      /* Retry once if a high-variance inner PF realization collapsed */
      sub_ll = cr_pf_eval(
          &sp, tm[0], tm[1], tm[2], tm[3], init_sd,
          state_cur, state_tmp, lrt_cur, lrt_tmp, rt_step, y_step,
          inf_buf, inf_tmp, log_w, norm_w, anc_step, anc_mat, lrt_all,
          ess_vec, 1
      );
    }
    if (!R_FINITE(sub_ll)) {
      PutRNGstate();
      UNPROTECT(nprot);
      Rf_error("SMC2 trajectory reconstruction produced non-finite likelihood");
    }
    ref_ll_sum += sub_ll;
    ++ref_ll_n;
    int32_t n_slice = p_hi - p_lo;
    memcpy(
        state_comp + (size_t)p_lo * (size_t)sp.state_len,
        state_cur + (size_t)p_lo * (size_t)sp.state_len,
        (size_t)n_slice * (size_t)sp.state_len * sizeof(double)
    );
    memcpy(
        lrt_comp + (size_t)p_lo * (size_t)S,
        lrt_cur + (size_t)p_lo * (size_t)S,
        (size_t)n_slice * (size_t)S * sizeof(double)
    );
    memcpy(
        inf_comp + (size_t)p_lo * ib_stride,
        inf_buf + (size_t)p_lo * ib_stride,
        (size_t)n_slice * ib_stride * sizeof(double)
    );
    for (int32_t p = p_lo; p < p_hi; ++p) {
      disp_per_p[p] = tm[3];
    }
    double w_slice = (double)n_slice / (double)P;
    for (int32_t t = 0; t < T; ++t) {
      ess_comp[t] += w_slice * ess_vec[t];
    }
    trace_pf_slice(
        &sp, p_lo, p_hi, inf_buf, lrt_all, anc_mat,
        REAL(s_rt), REAL(s_inf), REAL(s_rep)
    );
  }

  SEXP s_nc = PROTECT(build_nowcast_draws(&sp, disp_per_p, n_nc, inf_comp));
  ++nprot;
  PutRNGstate();

  double ref_ll = (ref_ll_n > 0) ? (ref_ll_sum / (double)ref_ll_n) : log_ev;
  SEXP s_pf = PROTECT(pack_pf_result(
      &sp, ref_ll, s_rt, s_inf, s_rep, s_nc,
      state_comp, lrt_comp, inf_comp, ess_comp
  ));
  ++nprot;
  SEXP s_theta = PROTECT(Rf_allocMatrix(REALSXP, 4, M));
  ++nprot;
  memcpy(REAL(s_theta), theta, 4 * (size_t)M * sizeof(double));
  SEXP s_llm = PROTECT(Rf_allocVector(REALSXP, M));
  ++nprot;
  memcpy(REAL(s_llm), ll_m, (size_t)M * sizeof(double));
  double acc_rate = (n_prop > 0) ? ((double)n_acc / (double)n_prop) : NA_REAL;

  SEXP s_ev = PROTECT(Rf_ScalarReal(log_ev));
  ++nprot;
  SEXP s_oess = PROTECT(Rf_ScalarReal(outer_ess));
  ++nprot;
  SEXP s_acc = PROTECT(Rf_ScalarReal(acc_rate));
  ++nprot;
  SEXP s_final_p = PROTECT(Rf_ScalarInteger(P_cur));
  ++nprot;
  SEXP s_nexp = PROTECT(Rf_ScalarInteger(n_expansions));
  ++nprot;

  const char *nms[] = {
      "theta_draws", "theta_log_lik", "log_evidence", "outer_ess",
      "accept_rate", "final_n_particles", "n_expansions", "pf", ""
  };
  SEXP res = PROTECT(Rf_mkNamed(VECSXP, nms));
  ++nprot;
  SET_VECTOR_ELT(res, 0, s_theta);
  SET_VECTOR_ELT(res, 1, s_llm);
  SET_VECTOR_ELT(res, 2, s_ev);
  SET_VECTOR_ELT(res, 3, s_oess);
  SET_VECTOR_ELT(res, 4, s_acc);
  SET_VECTOR_ELT(res, 5, s_final_p);
  SET_VECTOR_ELT(res, 6, s_nexp);
  SET_VECTOR_ELT(res, 7, s_pf);

  UNPROTECT(nprot);
  return res;
}
