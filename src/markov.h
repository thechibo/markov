#ifndef MARKOV_NATIVE_H
#define MARKOV_NATIVE_H

#include <Rinternals.h>

SEXP markov_sim_paths(SEXP transition, SEXP lengths, SEXP starts, SEXP initial);

#endif
