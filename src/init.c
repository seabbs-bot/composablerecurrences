#include "cr_loader.h"
#include <R_ext/Rdynload.h>

static const R_CallMethodDef CallEntries[] = {
    {"c_cr_load_lib", (DL_FUNC)&c_cr_load_lib, 1},
    {"c_cr_is_loaded", (DL_FUNC)&c_cr_is_loaded, 0},
    {"c_cr_abi_version", (DL_FUNC)&c_cr_abi_version, 0},
    {"c_cr_recurrence_sizes", (DL_FUNC)&c_cr_recurrence_sizes, 3},
    {"c_cr_recurrence_run", (DL_FUNC)&c_cr_recurrence_run, 14},
    {"c_cr_step_particles", (DL_FUNC)&c_cr_step_particles, 17},
    {"c_cr_recurrence_simple", (DL_FUNC)&c_cr_recurrence_simple, 8},
    {"c_cr_recurrence_depletion", (DL_FUNC)&c_cr_recurrence_depletion, 12},
    {"c_cr_convolve", (DL_FUNC)&c_cr_convolve, 9},
    {"c_cr_contributions", (DL_FUNC)&c_cr_contributions, 10},
    {"c_cr_table_contributions", (DL_FUNC)&c_cr_table_contributions, 6},
    {"c_cr_window_sums", (DL_FUNC)&c_cr_window_sums, 6},
    {"c_cr_growth", (DL_FUNC)&c_cr_growth, 6},
    {"c_cr_compose_delays", (DL_FUNC)&c_cr_compose_delays, 2},
    {"c_cr_smc_run", (DL_FUNC)&c_cr_smc_run, 1},
    {"c_cr_smc2_run", (DL_FUNC)&c_cr_smc2_run, 1},
    {NULL, NULL, 0}
};

void R_init_composablerecurrences(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
