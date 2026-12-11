#include "cr_loader.h"
#include <string.h>

static const double *opt_real(SEXP x) {
  return (x == R_NilValue) ? NULL : REAL(x);
}

static double *opt_real_mut(SEXP x) {
  return (x == R_NilValue) ? NULL : REAL(x);
}

static uint64_t next_r_seed(void) {
  GetRNGstate();
  uint32_t hi = (uint32_t)(unif_rand() * 4294967296.0);
  uint32_t lo = (uint32_t)(unif_rand() * 4294967296.0);
  PutRNGstate();
  return ((uint64_t)hi << 32) | (uint64_t)lo;
}

typedef struct {
  SEXP ess;
  SEXP rt;
  SEXP inf;
  SEXP rep;
  SEXP nc;
  SEXP state;
  SEXP lrt;
  SEXP dtail;
} cr_pf_sexp_t;

static void parse_smc_base(
    const cr_api_table_t *api,
    SEXP s_cfg,
    cr_smc_spec_t *sp,
    cr_kernel_t *gi,
    cr_coupling_t *coup,
    cr_modifier_t **mods_out
) {
  memset(sp, 0, sizeof(*sp));
  cr_parse_kernel(VECTOR_ELT(s_cfg, 0), gi);
  cr_parse_coupling(VECTOR_ELT(s_cfg, 1), coup);
  int32_t n_mods = cr_parse_modifiers(VECTOR_ELT(s_cfg, 2), mods_out);

  sp->gi_kernel = gi;
  sp->coupling = coup;
  sp->n_modifiers = n_mods;
  sp->modifiers = *mods_out;
  sp->n_strata = INTEGER(VECTOR_ELT(s_cfg, 3))[0];
  sp->n_times = INTEGER(VECTOR_ELT(s_cfg, 4))[0];
  sp->n_particles = INTEGER(VECTOR_ELT(s_cfg, 5))[0];
  sp->n_pre_delay = INTEGER(VECTOR_ELT(s_cfg, 6))[0];
  sp->n_delay = INTEGER(VECTOR_ELT(s_cfg, 7))[0];
  sp->n_trunc = INTEGER(VECTOR_ELT(s_cfg, 8))[0];
  sp->start_time = INTEGER(VECTOR_ELT(s_cfg, 9))[0];
  sp->n_init_hist = INTEGER(VECTOR_ELT(s_cfg, 10))[0];
  sp->n_delay_tail = INTEGER(VECTOR_ELT(s_cfg, 11))[0];
  sp->obs_mode = INTEGER(VECTOR_ELT(s_cfg, 12))[0];
  sp->ar_order = INTEGER(VECTOR_ELT(s_cfg, 13))[0];
  sp->dow_len = INTEGER(VECTOR_ELT(s_cfg, 14))[0];
  sp->start_dow = INTEGER(VECTOR_ELT(s_cfg, 15))[0];
  sp->n_nowcast = INTEGER(VECTOR_ELT(s_cfg, 16))[0];
  sp->obs_cases = opt_real(VECTOR_ELT(s_cfg, 17));
  sp->obs_tri = opt_real(VECTOR_ELT(s_cfg, 18));
  sp->pre_delay_w = opt_real(VECTOR_ELT(s_cfg, 19));
  sp->delay_w = opt_real(VECTOR_ELT(s_cfg, 20));
  sp->trunc_w = opt_real(VECTOR_ELT(s_cfg, 21));
  sp->dow_w = opt_real(VECTOR_ELT(s_cfg, 22));
  sp->rho = opt_real(VECTOR_ELT(s_cfg, 23));
  sp->imports = opt_real(VECTOR_ELT(s_cfg, 24));
  sp->init_hist = opt_real(VECTOR_ELT(s_cfg, 25));
  sp->init_state = opt_real(VECTOR_ELT(s_cfg, 26));
  sp->init_lrt = opt_real(VECTOR_ELT(s_cfg, 27));
  sp->init_dtail = opt_real(VECTOR_ELT(s_cfg, 28));
  sp->mu_log_r = opt_real(VECTOR_ELT(s_cfg, 29));
  sp->ess_thresh = REAL(VECTOR_ELT(s_cfg, 30))[0];
  sp->seed = next_r_seed();

  int32_t state_len = 0;
  int32_t trace_rows = 0;
  int32_t st = api->recurrence_sizes(
      &state_len, &trace_rows, gi, n_mods, *mods_out, sp->n_strata
  );
  cr_check_status(st, "cr_recurrence_sizes");
  sp->state_len = state_len;
}

static void alloc_pf_out(
    const cr_smc_spec_t *sp,
    int32_t cap_p,
    cr_smc_out_t *out,
    cr_pf_sexp_t *sx,
    int *nprot
) {
  int32_t S = sp->n_strata;
  int32_t T = sp->n_times;
  int32_t arp = sp->ar_order;
  int32_t slen = sp->state_len;
  int32_t l_pre = sp->n_pre_delay;
  int32_t l_d = sp->n_delay;
  int32_t keep_req = ((l_pre > 0) ? (l_pre - 1) : 0) + l_d - 1;
  if (keep_req < 0) {
    keep_req = 0;
  }
  int32_t tail_len =
      (sp->init_dtail == NULL && sp->obs_mode == 0 && sp->n_delay_tail == 0)
          ? ((sp->n_init_hist < keep_req) ? sp->n_init_hist : keep_req)
          : sp->n_delay_tail;
  int32_t tot_len = tail_len + T;
  int32_t keep_tail = (keep_req < tot_len) ? keep_req : tot_len;

  sx->ess = PROTECT(Rf_allocVector(REALSXP, T));
  ++(*nprot);
  sx->rt = PROTECT(Rf_alloc3DArray(REALSXP, S, T, cap_p));
  ++(*nprot);
  sx->inf = PROTECT(Rf_alloc3DArray(REALSXP, S, T, cap_p));
  ++(*nprot);
  sx->rep = PROTECT(Rf_alloc3DArray(REALSXP, S, T, cap_p));
  ++(*nprot);
  sx->nc = R_NilValue;
  if (sp->n_nowcast > 0) {
    int32_t nc_cap = (sp->n_nowcast < cap_p) ? sp->n_nowcast : cap_p;
    sx->nc = PROTECT(Rf_alloc3DArray(REALSXP, S, T, nc_cap));
    ++(*nprot);
  }
  sx->state = R_NilValue;
  if (slen > 0) {
    sx->state = PROTECT(Rf_allocMatrix(REALSXP, slen, cap_p));
    ++(*nprot);
  }
  sx->lrt = PROTECT(Rf_alloc3DArray(REALSXP, S, arp, cap_p));
  ++(*nprot);
  sx->dtail = R_NilValue;
  if (keep_tail > 0) {
    sx->dtail = PROTECT(Rf_alloc3DArray(REALSXP, S, keep_tail, cap_p));
    ++(*nprot);
  }

  memset(out, 0, sizeof(*out));
  out->ess = REAL(sx->ess);
  out->rt_draws = REAL(sx->rt);
  out->inf_draws = REAL(sx->inf);
  out->rep_draws = REAL(sx->rep);
  out->nowcast_draws = opt_real_mut(sx->nc);
  out->final_state = opt_real_mut(sx->state);
  out->final_log_rt = REAL(sx->lrt);
  out->final_delay_tail = opt_real_mut(sx->dtail);
}

static SEXP pack_pf_result(
    double log_lik, const cr_pf_sexp_t *sx, int *nprot
) {
  SEXP s_ll = PROTECT(Rf_ScalarReal(log_lik));
  ++(*nprot);
  const char *nms[] = {
      "log_lik", "ess", "rt_draws", "infections_draws",
      "expected_reports_draws", "nowcast_draws", "final_state",
      "final_log_rt", "final_delay_tail", ""
  };
  SEXP res = PROTECT(Rf_mkNamed(VECSXP, nms));
  ++(*nprot);
  SET_VECTOR_ELT(res, 0, s_ll);
  SET_VECTOR_ELT(res, 1, sx->ess);
  SET_VECTOR_ELT(res, 2, sx->rt);
  SET_VECTOR_ELT(res, 3, sx->inf);
  SET_VECTOR_ELT(res, 4, sx->rep);
  SET_VECTOR_ELT(res, 5, sx->nc);
  SET_VECTOR_ELT(res, 6, sx->state);
  SET_VECTOR_ELT(res, 7, sx->lrt);
  SET_VECTOR_ELT(res, 8, sx->dtail);
  return res;
}

SEXP c_cr_compose_delays(SEXP s_delays, SEXP s_strata) {
  const cr_api_table_t *api = cr_require_api();
  int32_t S = INTEGER(s_strata)[0];
  int32_t n_delays = (int32_t)Rf_length(s_delays);
  int32_t *lens = (int32_t *)R_alloc((size_t)n_delays, sizeof(int32_t));
  size_t tot_in = 0;
  int32_t out_len = 1 - n_delays;
  for (int32_t i = 0; i < n_delays; ++i) {
    int32_t li = (int32_t)Rf_ncols(VECTOR_ELT(s_delays, i));
    lens[i] = li;
    tot_in += (size_t)S * (size_t)li;
    out_len += li;
  }
  double *flat = (double *)R_alloc(tot_in, sizeof(double));
  size_t off = 0;
  for (int32_t i = 0; i < n_delays; ++i) {
    size_t n_el = (size_t)S * (size_t)lens[i];
    memcpy(flat + off, REAL(VECTOR_ELT(s_delays, i)), n_el * sizeof(double));
    off += n_el;
  }
  SEXP s_out = PROTECT(Rf_allocMatrix(REALSXP, S, out_len));
  int32_t st = api->compose_delays(REAL(s_out), flat, lens, n_delays, S);
  cr_check_status(st, "cr_compose_delays");
  UNPROTECT(1);
  return s_out;
}

SEXP c_cr_smc_run(SEXP s_cfg) {
  const cr_api_table_t *api = cr_require_api();
  cr_kernel_t gi;
  cr_coupling_t coup;
  cr_modifier_t *mods = NULL;
  cr_smc_spec_t sp;
  parse_smc_base(api, s_cfg, &sp, &gi, &coup, &mods);

  sp.sigma_global = REAL(VECTOR_ELT(s_cfg, 31))[0];
  sp.sigma_local = REAL(VECTOR_ELT(s_cfg, 32))[0];
  sp.phi = REAL(VECTOR_ELT(s_cfg, 33));
  sp.dispersion = REAL(VECTOR_ELT(s_cfg, 34))[0];
  sp.init_sd = REAL(VECTOR_ELT(s_cfg, 35))[0];

  int nprot = 0;
  cr_smc_out_t out;
  cr_pf_sexp_t sx;
  alloc_pf_out(&sp, sp.n_particles, &out, &sx, &nprot);

  int32_t st = api->smc_run(&sp, &out);
  cr_check_status(st, "cr_smc_run");

  SEXP res = pack_pf_result(out.log_lik, &sx, &nprot);
  UNPROTECT(nprot);
  return res;
}

SEXP c_cr_smc2_run(SEXP s_cfg) {
  const cr_api_table_t *api = cr_require_api();
  cr_kernel_t gi;
  cr_coupling_t coup;
  cr_modifier_t *mods = NULL;
  cr_smc2_spec_t sp2;
  memset(&sp2, 0, sizeof(sp2));
  parse_smc_base(api, s_cfg, &sp2.base, &gi, &coup, &mods);

  sp2.max_particles = INTEGER(VECTOR_ELT(s_cfg, 31))[0];
  sp2.n_param_particles = INTEGER(VECTOR_ELT(s_cfg, 32))[0];
  sp2.n_rejuvenate = INTEGER(VECTOR_ELT(s_cfg, 33))[0];
  sp2.proposal_mode = INTEGER(VECTOR_ELT(s_cfg, 34))[0];
  sp2.estimate_dow = INTEGER(VECTOR_ELT(s_cfg, 35))[0];
  sp2.min_accept_rate = REAL(VECTOR_ELT(s_cfg, 36))[0];
  sp2.proposal_scale = REAL(VECTOR_ELT(s_cfg, 37))[0];
  sp2.dow_prior_sd = REAL(VECTOR_ELT(s_cfg, 38))[0];
  sp2.prior_lower = REAL(VECTOR_ELT(s_cfg, 39));
  sp2.prior_upper = REAL(VECTOR_ELT(s_cfg, 40));
  sp2.proposal_sd = opt_real(VECTOR_ELT(s_cfg, 41));
  sp2.theta_init = REAL(VECTOR_ELT(s_cfg, 42));
  sp2.dow_init = opt_real(VECTOR_ELT(s_cfg, 43));
  sp2.base.init_sd = REAL(VECTOR_ELT(s_cfg, 44))[0];

  int32_t arp = sp2.base.ar_order;
  int32_t d_core = 3 + arp;
  int32_t M = sp2.n_param_particles;
  int32_t dw = sp2.base.dow_len;

  int nprot = 0;
  cr_smc2_out_t out2;
  memset(&out2, 0, sizeof(out2));
  cr_pf_sexp_t sx;
  alloc_pf_out(&sp2.base, sp2.max_particles, &out2.pf, &sx, &nprot);

  SEXP s_theta = PROTECT(Rf_allocMatrix(REALSXP, d_core, M));
  ++nprot;
  SEXP s_llm = PROTECT(Rf_allocVector(REALSXP, M));
  ++nprot;
  SEXP s_dow = R_NilValue;
  if (sp2.estimate_dow != 0 && dw >= 2) {
    s_dow = PROTECT(Rf_allocMatrix(REALSXP, dw, M));
    ++nprot;
  }
  out2.theta_draws = REAL(s_theta);
  out2.param_log_liks = REAL(s_llm);
  out2.dow_draws = opt_real_mut(s_dow);

  int32_t st = api->smc2_run(&sp2, &out2);
  cr_check_status(st, "cr_smc2_run");

  SEXP s_pf = pack_pf_result(out2.pf.log_lik, &sx, &nprot);
  SEXP s_ev = PROTECT(Rf_ScalarReal(out2.log_evidence));
  ++nprot;
  SEXP s_oess = PROTECT(Rf_ScalarReal(out2.outer_ess));
  ++nprot;
  SEXP s_acc = PROTECT(Rf_ScalarReal(out2.accept_rate));
  ++nprot;
  SEXP s_final_p = PROTECT(Rf_ScalarInteger(out2.final_n_particles));
  ++nprot;
  SEXP s_nexp = PROTECT(Rf_ScalarInteger(out2.n_expansions));
  ++nprot;

  const char *nms[] = {
      "theta_draws", "theta_log_lik", "dow_draws", "log_evidence",
      "outer_ess", "accept_rate", "final_n_particles", "n_expansions",
      "pf", ""
  };
  SEXP res = PROTECT(Rf_mkNamed(VECSXP, nms));
  ++nprot;
  SET_VECTOR_ELT(res, 0, s_theta);
  SET_VECTOR_ELT(res, 1, s_llm);
  SET_VECTOR_ELT(res, 2, s_dow);
  SET_VECTOR_ELT(res, 3, s_ev);
  SET_VECTOR_ELT(res, 4, s_oess);
  SET_VECTOR_ELT(res, 5, s_acc);
  SET_VECTOR_ELT(res, 6, s_final_p);
  SET_VECTOR_ELT(res, 7, s_nexp);
  SET_VECTOR_ELT(res, 8, s_pf);

  UNPROTECT(nprot);
  return res;
}
