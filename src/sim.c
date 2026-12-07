#include <R.h>
#include "markov.h"
#include <R_ext/Random.h>
#include <R_ext/Utils.h>

struct sampling_row {
    double *cutoffs;
    int *states;
};

struct simulation {
    const double *transition;
    const double *initial;
    const int *lengths;
    const int *starts;
    int nstates;
    int npaths;
    struct sampling_row *rows;
    SEXP paths;
};

/* Match sample.int(size = 1, prob = ...) by normalizing the weights,
   using R's descending sort for ties, and accumulating in that order. */
static void prepare_row(struct sampling_row *row, const double *weights,
                        int size, int stride)
{
    row->cutoffs = (double *) R_alloc(size, sizeof(double));
    row->states = (int *) R_alloc(size, sizeof(int));
    double total = 0.0;
    for (int j = 0; j < size; ++j) {
        row->cutoffs[j] = weights[(size_t) j * stride];
        row->states[j] = j + 1;
        total += row->cutoffs[j];
    }
    for (int j = 0; j < size; ++j)
        row->cutoffs[j] /= total;
    revsort(row->cutoffs, row->states, size);
    for (int j = 1; j < size; ++j)
        row->cutoffs[j] += row->cutoffs[j - 1];
}

static int draw_state(const struct sampling_row *row, int size)
{
    double u = unif_rand();
    int lo = 0;
    int hi = size - 1;
    /* A draw beyond the rounded cutoffs selects the last state as in R. */
    while (lo < hi) {
        int mid = lo + (hi - lo) / 2;
        if (u <= row->cutoffs[mid])
            hi = mid;
        else
            lo = mid + 1;
    }
    return row->states[lo];
}

static SEXP draw_paths(void *data)
{
    struct simulation *sim = data;
    struct sampling_row initial = {NULL, NULL};
    int size = sim->nstates;
    for (int i = 0; i < sim->npaths; ++i) {
        if (i % 1024 == 0)
            R_CheckUserInterrupt();
        int current = sim->starts[i];
        if (current == NA_INTEGER) {
            if (initial.cutoffs == NULL)
                prepare_row(&initial, sim->initial, size, 1);
            current = draw_state(&initial, size);
        }

        int *path = INTEGER(VECTOR_ELT(sim->paths, i));
        path[0] = current;
        for (int t = 1; t < sim->lengths[i]; ++t) {
            if (t % 16384 == 0)
                R_CheckUserInterrupt();
            int row = current - 1;
            if (sim->rows[row].cutoffs == NULL)
                prepare_row(&sim->rows[row], sim->transition + row, size, size);
            current = draw_state(&sim->rows[row], size);
            path[t] = current;
        }
    }
    return sim->paths;
}

static void save_rng_state(void *data)
{
    (void) data;
    PutRNGstate();
}

/* The R wrapper validates the probabilities, lengths and starting states. */
SEXP markov_sim_paths(SEXP transition, SEXP lengths, SEXP starts, SEXP initial)
{
    int size = Rf_nrows(transition);
    int npaths = Rf_length(lengths);
    SEXP paths = PROTECT(Rf_allocVector(VECSXP, npaths));
    struct sampling_row *rows = (struct sampling_row *) R_alloc(size, sizeof(*rows));
    for (int j = 0; j < size; ++j)
        rows[j].cutoffs = NULL;

    struct simulation sim = {
        REAL(transition), REAL(initial), INTEGER(lengths), INTEGER(starts),
        size, npaths, rows, paths
    };
    int uses_rng = 0;
    for (int i = 0; i < npaths; ++i) {
        SEXP path = Rf_allocVector(INTSXP, sim.lengths[i]);
        SET_VECTOR_ELT(paths, i, path);
        if (sim.lengths[i] > 1 || sim.starts[i] == NA_INTEGER)
            uses_rng = 1;
    }
    if (uses_rng) {
        GetRNGstate();
        R_ExecWithCleanup(draw_paths, &sim, save_rng_state, NULL);
    } else {
        draw_paths(&sim);
    }
    UNPROTECT(1);
    return paths;
}
