#include "markov.h"
#include <R.h>
#include <R_ext/Utils.h>
#include <string.h>

/* Form the diagonal from explicit outgoing probabilities, preserving exits
   even when subtracting the stored self-transition from one would lose them. */
SEXP markov_exit_system(SEXP x, SEXP positions)
{
    int n = Rf_nrows(x), count = Rf_length(positions);
    if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x) || n != Rf_ncols(x) ||
        TYPEOF(positions) != INTSXP || count < 1 || count > n)
        Rf_error("Invalid exit-system inputs.");
    const double *transition = REAL(x);
    const int *states = INTEGER(positions);
    int *included = (int *) R_alloc(n, sizeof(int));
    long double *external = (long double *) R_alloc(count, sizeof(long double));
    long double *internal = (long double *) R_alloc(count, sizeof(long double));
    memset(included, 0, (size_t) n * sizeof(int));
    for (int i = 0; i < count; ++i) {
        int state = states[i];
        if (state < 1 || state > n || included[state - 1])
            Rf_error("Invalid exit-system states.");
        included[state - 1] = 1;
        external[i] = internal[i] = 0;
    }

    SEXP result = PROTECT(Rf_allocVector(VECSXP, 3));
    SEXP system = PROTECT(Rf_allocMatrix(REALSXP, count, count));
    SEXP exit = PROTECT(Rf_allocVector(REALSXP, count));
    SEXP scale = PROTECT(Rf_allocVector(REALSXP, count));
    double *matrix = REAL(system), *exits = REAL(exit), *scales = REAL(scale);
    for (int j = 0; j < n; ++j) {
        if (j % 256 == 0) R_CheckUserInterrupt();
        if (included[j]) continue;
        const double *column = transition + (size_t) j * n;
        for (int i = 0; i < count; ++i) external[i] += column[states[i] - 1];
    }
    for (int j = 0; j < count; ++j) {
        if (j % 256 == 0) R_CheckUserInterrupt();
        const double *column = transition + (size_t) (states[j] - 1) * n;
        for (int i = 0; i < count; ++i) {
            if (i == j) continue;
            double rate = column[states[i] - 1];
            internal[i] += rate;
            matrix[(size_t) j * count + i] = -rate;
        }
    }
    for (int i = 0; i < count; ++i) {
        exits[i] = (double) external[i];
        scales[i] = exits[i] + (double) internal[i];
        matrix[(size_t) i * count + i] = scales[i];
    }

    SET_VECTOR_ELT(result, 0, system);
    SET_VECTOR_ELT(result, 1, exit);
    SET_VECTOR_ELT(result, 2, scale);
    UNPROTECT(4);
    return result;
}
