#ifndef MARKOV_NATIVE_H
#define MARKOV_NATIVE_H

#include <Rinternals.h>

SEXP markov_sim_paths(SEXP transition, SEXP lengths, SEXP starts, SEXP initial);
SEXP markov_class_ids(SEXP transition);
SEXP markov_gth(SEXP transition);
SEXP markov_matrix_power(SEXP x, SEXP k, SEXP list_result);
SEXP markov_scalar_matrix_power(SEXP x, SEXP k);
SEXP markov_operational_curve(SEXP x, SEXP initial, SEXP up, SEXP time, SEXP survival);
SEXP markov_exit_system(SEXP x, SEXP positions);

#endif
