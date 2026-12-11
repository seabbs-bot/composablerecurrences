#ifndef CR_R_LOADER_H
#define CR_R_LOADER_H

#include <R.h>
#include <Rinternals.h>
#include "composablerecurrences.h"

typedef int32_t (*cr_abi_version_fn)(void);
typedef int32_t (*cr_recurrence_sizes_fn)(
    int32_t *, int32_t *, const cr_kernel_t *, int32_t,
    const cr_modifier_t *, int32_t
);
typedef int32_t (*cr_recurrence_run_fn)(
    double *, double *, double *, double *, const cr_kernel_t *,
    const cr_coupling_t *, int32_t, const cr_modifier_t *,
    const cr_param_t *, const cr_param_t *, const double *, int32_t,
    const double *, int32_t, int32_t, int32_t
);
typedef int32_t (*cr_step_particles_fn)(
    double *, double *, double *, double *, const cr_kernel_t *,
    const cr_coupling_t *, int32_t, const cr_modifier_t *,
    const cr_param_t *, const cr_param_t *, const double *, int32_t,
    int32_t, const double *, int32_t, int32_t, int32_t, int32_t
);
typedef int32_t (*cr_recurrence_simple_fn)(
    double *, const double *, int32_t, const double *, const double *,
    const double *, const double *, int32_t, int32_t, int32_t
);
typedef int32_t (*cr_recurrence_depletion_fn)(
    double *, double *, const double *, int32_t, const double *,
    const double *, int32_t, int32_t, double, const double *,
    const double *, const double *, int32_t, int32_t, int32_t
);
typedef int32_t (*cr_convolve_fn)(
    double *, const double *, const cr_kernel_t *, const cr_param_t *,
    const double *, int32_t, int32_t, int32_t, int32_t, int32_t
);
typedef int32_t (*cr_contributions_fn)(
    double *, const double *, int32_t, const cr_kernel_t *,
    const cr_param_t *, const double *, int32_t, int32_t, int32_t,
    int32_t, int32_t
);
typedef int32_t (*cr_table_contributions_fn)(
    double *, const double *, int32_t, int32_t, int32_t, int32_t, int32_t
);
typedef int32_t (*cr_window_sums_fn)(
    double *, const double *, const int32_t *, const int32_t *, int32_t,
    int32_t, int32_t
);
typedef int32_t (*cr_growth_fn)(
    double *, double *, double *, const double *, int32_t, const double *,
    const double *, double, int32_t, int32_t
);
typedef int32_t (*cr_compose_delays_fn)(
    double *, const double *, const int32_t *, int32_t, int32_t
);
typedef int32_t (*cr_smc_run_fn)(
    const cr_smc_spec_t *, cr_smc_out_t *
);
typedef int32_t (*cr_smc2_run_fn)(
    const cr_smc2_spec_t *, cr_smc2_out_t *
);

typedef struct {
  int loaded;
  cr_abi_version_fn abi_version;
  cr_recurrence_sizes_fn recurrence_sizes;
  cr_recurrence_run_fn recurrence_run;
  cr_step_particles_fn step_particles;
  cr_recurrence_simple_fn recurrence_simple;
  cr_recurrence_depletion_fn recurrence_depletion;
  cr_convolve_fn convolve;
  cr_contributions_fn contributions;
  cr_table_contributions_fn table_contributions;
  cr_window_sums_fn window_sums;
  cr_growth_fn growth;
  cr_compose_delays_fn compose_delays;
  cr_smc_run_fn smc_run;
  cr_smc2_run_fn smc2_run;
} cr_api_table_t;

const cr_api_table_t *cr_require_api(void);
void cr_check_status(int32_t status, const char *where);
void cr_parse_kernel(SEXP s_kernel, cr_kernel_t *out);
void cr_parse_coupling(SEXP s_coup, cr_coupling_t *out);
int cr_parse_param(SEXP s_param, cr_param_t *out);
int32_t cr_parse_modifiers(SEXP s_mods, cr_modifier_t **mods_out);

SEXP c_cr_load_lib(SEXP s_path);
SEXP c_cr_is_loaded(void);
SEXP c_cr_abi_version(void);
SEXP c_cr_recurrence_sizes(SEXP s_kernel, SEXP s_mods, SEXP s_strata);
SEXP c_cr_recurrence_run(
    SEXP s_kernel, SEXP s_coup, SEXP s_mods, SEXP s_gain, SEXP s_add,
    SEXP s_hist, SEXP s_nhist, SEXP s_state_in, SEXP s_start,
    SEXP s_strata, SEXP s_times, SEXP s_want_state, SEXP s_want_pressure,
    SEXP s_trace_rows
);
SEXP c_cr_step_particles(
    SEXP s_kernel, SEXP s_coup, SEXP s_mods, SEXP s_gain, SEXP s_add,
    SEXP s_hist, SEXP s_nhist, SEXP s_hist_per_p, SEXP s_state_in,
    SEXP s_start, SEXP s_strata, SEXP s_times, SEXP s_particles,
    SEXP s_state_len, SEXP s_want_state, SEXP s_want_pressure,
    SEXP s_trace_rows
);
SEXP c_cr_recurrence_simple(
    SEXP s_gi, SEXP s_coup, SEXP s_r, SEXP s_add, SEXP s_hist,
    SEXP s_nhist, SEXP s_strata, SEXP s_times
);
SEXP c_cr_recurrence_depletion(
    SEXP s_gi, SEXP s_coup, SEXP s_pop, SEXP s_pop_ps, SEXP s_form,
    SEXP s_fparam, SEXP s_r, SEXP s_add, SEXP s_hist, SEXP s_nhist,
    SEXP s_strata, SEXP s_times
);
SEXP c_cr_convolve(
    SEXP s_input, SEXP s_kernel, SEXP s_gain, SEXP s_hist, SEXP s_nhist,
    SEXP s_start, SEXP s_strata, SEXP s_times, SEXP s_transpose
);
SEXP c_cr_contributions(
    SEXP s_input, SEXP s_nin, SEXP s_kernel, SEXP s_gain, SEXP s_hist,
    SEXP s_nhist, SEXP s_start, SEXP s_stop, SEXP s_strata, SEXP s_primary
);
SEXP c_cr_table_contributions(
    SEXP s_table, SEXP s_nlags, SEXP s_nin, SEXP s_start, SEXP s_stop,
    SEXP s_strata
);
SEXP c_cr_window_sums(
    SEXP s_input, SEXP s_firsts, SEXP s_ends, SEXP s_nwin, SEXP s_strata,
    SEXP s_times
);
SEXP c_cr_growth(
    SEXP s_gi, SEXP s_coup, SEXP s_gain, SEXP s_scale, SEXP s_nhist,
    SEXP s_strata
);
SEXP c_cr_compose_delays(SEXP s_delays, SEXP s_strata);
SEXP c_cr_smc_run(SEXP s_cfg);
SEXP c_cr_smc2_run(SEXP s_cfg);

#endif
