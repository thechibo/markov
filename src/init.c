#include "markov.h"
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

static const R_CallMethodDef call_entries[] = {
    {"C_sim_paths", (DL_FUNC) &markov_sim_paths, 4},
    {"C_matrix_power", (DL_FUNC) &markov_matrix_power, 3},
    {"C_scalar_matrix_power", (DL_FUNC) &markov_scalar_matrix_power, 2},
    {"C_operational_curve", (DL_FUNC) &markov_operational_curve, 5},
    {NULL, NULL, 0}
};

void attribute_visible R_init_markov(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_entries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
