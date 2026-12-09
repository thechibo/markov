#include <R.h>
#include "markov.h"
#include <R_ext/Utils.h>
#include <float.h>
#include <math.h>

struct gth_workspace {
    int size;
    double *matrix;
    double *rates;
    double *outgoing;
    double *weights;
    int *states;
};

static double log_add(double a, double b)
{
    if (a == R_NegInf) return b;
    if (b == R_NegInf) return a;
    if (a < b) {
        double temp = a;
        a = b;
        b = temp;
    }
    return a + log1p(exp(b - a));
}

static void initialize_gth(struct gth_workspace *work, const double *input,
                           int log_scale)
{
    int n = work->size;
    for (int i = 0; i < n; ++i) {
        work->rates[i] = log_scale ? R_NegInf : 0.0;
        work->states[i] = i;
    }
    for (int j = 0; j < n; ++j) {
        size_t offset = (size_t) n * j;
        for (int i = 0; i < n; ++i) {
            double rate = i == j ? 0.0 : input[offset + i];
            if (log_scale) {
                rate = rate > 0.0 ? log(rate) : R_NegInf;
                work->rates[i] = log_add(work->rates[i], rate);
            } else {
                work->rates[i] += rate;
            }
            work->matrix[offset + i] = rate;
        }
    }
}

static void swap(double *a, double *b)
{
    double temp = *a;
    *a = *b;
    *b = temp;
}

/* Put the state with the largest exit rate at the end of the active block.
   The rows of eliminated columns still hold weights for back substitution. */
static double prepare_pivot(struct gth_workspace *work, int last)
{
    int n = work->size;
    int pivot = 0;
    for (int i = 1; i <= last; ++i) {
        if (work->rates[i] > work->rates[pivot]) pivot = i;
    }
    if (pivot != last) {
        int state = work->states[last];
        work->states[last] = work->states[pivot];
        work->states[pivot] = state;
        for (int j = 0; j < n; ++j) {
            double *column = work->matrix + (size_t) n * j;
            swap(column + pivot, column + last);
        }
        double *pivot_col = work->matrix + (size_t) n * pivot;
        double *last_col = work->matrix + (size_t) n * last;
        for (int i = 0; i <= last; ++i) swap(pivot_col + i, last_col + i);
    }
    return work->rates[pivot];
}

/* GTH uses nonnegative updates. Detect a product entering the subnormal
   range before rounding it, with the exact products by zero or one skipped. */
static int small_product(double a, double b)
{
    return a > 0.0 && b > 0.0 && a != 1.0 && b != 1.0 && a < DBL_MIN / b;
}

static int gth_double(struct gth_workspace *work)
{
    int n = work->size;
    for (int m = n - 1; m > 0; --m) {
        if (m % 32 == 0) R_CheckUserInterrupt();
        double rate = prepare_pivot(work, m);
        if (rate <= 0.0 || !R_FINITE(rate)) return 0;
        double *incoming = work->matrix + (size_t) n * m;
        double min_incoming = R_PosInf, min_outgoing = R_PosInf;
        for (int i = 0; i < m; ++i) {
            double entry = incoming[i];
            incoming[i] /= rate;
            if (entry > 0.0 && incoming[i] == 0.0) return 0;
            work->outgoing[i] = work->matrix[(size_t) n * i + m];
            if (incoming[i] > 0.0 && incoming[i] != 1.0 && incoming[i] < min_incoming)
                min_incoming = incoming[i];
            if (work->outgoing[i] > 0.0 && work->outgoing[i] != 1.0 &&
                work->outgoing[i] < min_outgoing)
                min_outgoing = work->outgoing[i];
            work->rates[i] = 0.0;
        }
        /* With one active state left, the only update would be diagonal. */
        if (m > 1 && small_product(min_incoming, min_outgoing)) return 0;

        /* Remove the pivot and accumulate the next exit rates in the same pass. */
        for (int j = 0; j < m; ++j) {
            double *column = work->matrix + (size_t) n * j;
            double outgoing = work->outgoing[j];
            if (outgoing == 0.0) {
                for (int i = 0; i < m; ++i) work->rates[i] += column[i];
                continue;
            }
            for (int i = 0; i < j; ++i) {
                column[i] += incoming[i] * outgoing;
                work->rates[i] += column[i];
            }
            column[j] = 0.0;
            for (int i = j + 1; i < m; ++i) {
                column[i] += incoming[i] * outgoing;
                work->rates[i] += column[i];
            }
        }
    }

    work->weights[0] = 1.0;
    for (int m = 1; m < n; ++m) {
        const double *incoming = work->matrix + (size_t) n * m;
        double weight = 0.0;
        for (int i = 0; i < m; ++i) {
            double value = work->weights[i];
            if (small_product(value, incoming[i])) return 0;
            weight += value * incoming[i];
        }
        if (weight <= 0.0) return 0;
        double scale = 1.0 + weight;
        for (int i = 0; i < m; ++i) {
            work->weights[i] /= scale;
            if (scale != 1.0 && work->weights[i] < DBL_MIN) return 0;
        }
        work->weights[m] = weight / scale;
        if (work->weights[m] == 0.0) return 0;
    }
    return 1;
}

static void gth_log(struct gth_workspace *work)
{
    int n = work->size;
    for (int m = n - 1; m > 0; --m) {
        if (m % 32 == 0) R_CheckUserInterrupt();
        double rate = prepare_pivot(work, m);
        if (!R_FINITE(rate))
            Rf_error("Could not compute a valid stationary distribution: no finite elimination rate.");
        double *incoming = work->matrix + (size_t) n * m;
        for (int i = 0; i < m; ++i) {
            incoming[i] -= rate;
            work->outgoing[i] = work->matrix[(size_t) n * i + m];
            work->rates[i] = R_NegInf;
        }
        for (int j = 0; j < m; ++j) {
            double *column = work->matrix + (size_t) n * j;
            double outgoing = work->outgoing[j];
            for (int i = 0; i < m; ++i) {
                column[i] = i == j ? R_NegInf : log_add(column[i], incoming[i] + outgoing);
                work->rates[i] = log_add(work->rates[i], column[i]);
            }
        }
    }

    work->weights[0] = 0.0;
    for (int m = 1; m < n; ++m) {
        const double *incoming = work->matrix + (size_t) n * m;
        double weight = R_NegInf;
        for (int i = 0; i < m; ++i)
            weight = log_add(weight, work->weights[i] + incoming[i]);
        if (!R_FINITE(weight))
            Rf_error("Could not compute a valid stationary distribution: no finite state weight.");
        double scale = log1p(exp(weight));
        for (int i = 0; i < m; ++i) work->weights[i] -= scale;
        work->weights[m] = weight - scale;
    }
}

/* The R callers supply the transition matrix of one closed class.
   Grassmann, Taksar and Heyman (1985), doi:10.1287/opre.33.5.1107. */
SEXP markov_gth(SEXP transition)
{
    if (TYPEOF(transition) != REALSXP || !Rf_isMatrix(transition) ||
        Rf_nrows(transition) == 0 || Rf_nrows(transition) != Rf_ncols(transition))
        Rf_error("Stationary distribution computation requires a nonempty square double matrix.");
    int n = Rf_nrows(transition);
    if (n == 1) return Rf_ScalarReal(1.0);
    struct gth_workspace work = {
        n,
        (double *) R_alloc((size_t) n * n, sizeof(double)),
        (double *) R_alloc(n, sizeof(double)),
        (double *) R_alloc(n, sizeof(double)),
        (double *) R_alloc(n, sizeof(double)),
        (int *) R_alloc(n, sizeof(int))
    };
    const double *input = REAL(transition);
    initialize_gth(&work, input, 0);
    int retry = !gth_double(&work);
    if (retry) {
        initialize_gth(&work, input, 1);
        gth_log(&work);
    }
    SEXP result = PROTECT(Rf_allocVector(REALSXP, n));
    for (int i = 0; i < n; ++i) {
        REAL(result)[work.states[i]] = retry ? exp(work.weights[i]) : work.weights[i];
    }
    UNPROTECT(1);
    return result;
}
