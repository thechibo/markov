#include <R.h>
#include "markov.h"
#include <R_ext/Utils.h>

/* Iterative Tarjan (doi:10.1137/0201010) on the transpose.
   Its components are the same as those
   of the transition graph, and each search scans contiguous columns.
   The sign of each returned ID indicates whether its class is closed. */
SEXP markov_class_ids(SEXP transition)
{
    if (TYPEOF(transition) != REALSXP || !Rf_isMatrix(transition) ||
        Rf_nrows(transition) == 0 || Rf_nrows(transition) != Rf_ncols(transition))
        Rf_error("Communicating class computation requires a nonempty square double matrix.");

    int n = Rf_nrows(transition);
    const double *p = REAL(transition);
    int *index = (int *) R_alloc(n, sizeof(int));
    int *low = (int *) R_alloc(n, sizeof(int));
    int *next = (int *) R_alloc(n, sizeof(int));
    int *dfs = (int *) R_alloc(n, sizeof(int));
    int *stack = (int *) R_alloc(n, sizeof(int));
    SEXP result = PROTECT(Rf_allocVector(INTSXP, n));
    int *component = INTEGER(result);
    int visited = 0, finished = 0, depth = 0, top = 0, count = 0;

    for (int i = 0; i < n; ++i) {
        index[i] = -1;
        component[i] = 0;
    }

    for (int root = 0; root < n; ++root) {
        if (index[root] >= 0) continue;
        dfs[depth++] = root;
        stack[top++] = root;
        low[root] = index[root] = visited++;
        next[root] = 0;

        while (depth) {
            int v = dfs[depth - 1];
            const double *column = p + (size_t) n * v;
            int w = next[v];
            while (w < n && !(column[w] > 0.0)) ++w;
            if (w < n) {
                next[v] = w + 1;
                if (index[w] < 0) {
                    dfs[depth++] = w;
                    stack[top++] = w;
                    index[w] = low[w] = visited++;
                    next[w] = 0;
                } else if (component[w] == 0 && index[w] < low[v]) {
                    /* A visited vertex with no component is on the stack. */
                    low[v] = index[w];
                }
                continue;
            }

            if (finished++ % 128 == 0) R_CheckUserInterrupt();
            --depth;
            if (low[v] == index[v]) {
                ++count;
                do {
                    w = stack[--top];
                    component[w] = count;
                } while (w != v);
            }
            if (depth && low[v] < low[dfs[depth - 1]])
                low[dfs[depth - 1]] = low[v];
        }
    }

    if (count > 1) {
        int *closed = (int *) R_alloc((size_t) count + 1, sizeof(int));
        for (int i = 0; i < count; ++i) closed[i + 1] = 1;
        /* Closure uses the original direction, from rows to columns. */
        for (int j = 0; j < n; ++j) {
            if (j % 128 == 0) R_CheckUserInterrupt();
            int target = component[j];
            const double *column = p + (size_t) n * j;
            for (int i = 0; i < n; ++i) {
                if (component[i] != target && column[i] > 0.0)
                    closed[component[i]] = 0;
            }
        }
        for (int i = 0; i < n; ++i) {
            if (!closed[component[i]]) component[i] = -component[i];
        }
    }

    UNPROTECT(1);
    return result;
}
