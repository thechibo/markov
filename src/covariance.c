#include "markov.h"
#include <R.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <math.h>
#include <string.h>

static int covariance_size(SEXP x, SEXP stationary)
{
    int n = Rf_nrows(x);
    if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x) || n < 1 || n != Rf_ncols(x) ||
        TYPEOF(stationary) != REALSXP || XLENGTH(stationary) != n)
        Rf_error("Invalid covariance inputs.");
    if (n > INT_MAX / n) Rf_error("Too many states for a covariance matrix.");
    return n;
}

SEXP markov_transition_covariance(SEXP x, SEXP stationary)
{
    int n = covariance_size(x, stationary), n2 = n * n;
    const double *transition = REAL(x), *pi = REAL(stationary);
    SEXP result = PROTECT(Rf_allocMatrix(REALSXP, n2, n2));
    double *out = REAL(result);
    double *scaled = (double *) R_alloc(n, sizeof(double));
    memset(out, 0, (size_t) XLENGTH(result) * sizeof(double));
    for (int i = 0; i < n; ++i) {
        R_CheckUserInterrupt();
        /* Divide by sqrt(pi) before forming products to preserve rare pairs. */
        double root = pi[i] > 0 ? sqrt(pi[i]) : 1.0;
        double divisor = pi[i] > 0 ? 1.0 : pi[i];
        for (int j = 0; j < n; ++j) scaled[j] = transition[(size_t) j * n + i] / root;
        for (int j = 0; j < n; ++j) {
            double *column = out + (size_t) (i * n + j) * n2 + i * n;
            long double diagonal = 0;
            for (int k = 0; k < n; ++k) {
                if (k == j) continue;
                double joint = scaled[j] * scaled[k];
                column[k] = -joint / divisor;
                diagonal += joint;
            }
            column[j] = (double) diagonal / divisor;
        }
    }
    UNPROTECT(1);
    return result;
}

/* Subtract the modal destination first, as in the R implementation. */
static void center_factor(double *block, int rows, int columns, const double *p,
                          double stationary, double *center, double *reference)
{
    int mode = 0;
    for (int j = 1; j < columns; ++j) if (p[j] > p[mode]) mode = j;
    memcpy(reference, block + (size_t) mode * rows, (size_t) rows * sizeof(double));
    memset(center, 0, (size_t) rows * sizeof(double));
    for (int j = 0; j < columns; ++j) {
        double *column = block + (size_t) j * rows;
        for (int i = 0; i < rows; ++i) {
            column[i] -= reference[i];
            center[i] += column[i] * p[j];
        }
    }
    double root = sqrt(stationary);
    for (int j = 0; j < columns; ++j) {
        double *column = block + (size_t) j * rows;
        double weight = sqrt(p[j]) / root;
        for (int i = 0; i < rows; ++i) column[i] = (column[i] - center[i]) * weight;
    }
}

SEXP markov_stationary_factor(SEXP x, SEXP stationary, SEXP derivative)
{
    int n = covariance_size(x, stationary);
    if (TYPEOF(derivative) != REALSXP || !Rf_isMatrix(derivative) ||
        Rf_nrows(derivative) != n || Rf_ncols(derivative) != n)
        Rf_error("Invalid stationary covariance derivative.");
    const double *transition = REAL(x), *pi = REAL(stationary), *G = REAL(derivative);
    double *p = (double *) R_alloc(n, sizeof(double));
    double *center = (double *) R_alloc(n, sizeof(double));
    double *reference = (double *) R_alloc(n, sizeof(double));
    SEXP result = PROTECT(Rf_allocMatrix(REALSXP, n, n * n));
    for (int i = 0; i < n; ++i) {
        R_CheckUserInterrupt();
        double *block = REAL(result) + (size_t) i * n * n;
        for (int j = 0; j < n; ++j) {
            p[j] = transition[(size_t) j * n + i];
            for (int row = 0; row < n; ++row)
                block[(size_t) j * n + row] = pi[i] * G[(size_t) j * n + row];
        }
        center_factor(block, n, n, p, pi[i], center, reference);
    }
    UNPROTECT(1);
    return result;
}

SEXP markov_power_covariance(SEXP x, SEXP stationary, SEXP powers, SEXP diagonal)
{
    int n = covariance_size(x, stationary), n2 = n * n;
    int diagonal_only = Rf_asLogical(diagonal);
    if (TYPEOF(powers) != VECSXP || XLENGTH(powers) < 1)
        Rf_error("Expected a list of transition powers.");
    R_xlen_t k = XLENGTH(powers);
    const double **values = (const double **) R_alloc(k, sizeof(double *));
    for (R_xlen_t step = 0; step < k; ++step) {
        SEXP power = VECTOR_ELT(powers, step);
        if (TYPEOF(power) != REALSXP || !Rf_isMatrix(power) ||
            Rf_nrows(power) != n || Rf_ncols(power) != n)
            Rf_error("Invalid transition power.");
        values[step] = REAL(power);
    }

    const double *transition = REAL(x), *pi = REAL(stationary);
    int *counts = (int *) R_alloc(n, sizeof(int));
    int total = 0, largest = 0;
    for (int i = 0; i < n; ++i) {
        int count = 0;
        for (int j = 0; j < n; ++j) count += transition[(size_t) j * n + i] > 0;
        counts[i] = count;
        if (count > 1) total += count;
        if (count > largest) largest = count;
    }
    SEXP result = PROTECT(diagonal_only ? Rf_allocVector(REALSXP, n2) :
                         Rf_allocMatrix(REALSXP, n2, total));
    double *out = REAL(result);
    double *scratch = diagonal_only ? (double *) R_alloc((size_t) largest * n2, sizeof(double)) : NULL;
    double *center = (double *) R_alloc(n2, sizeof(double));
    double *reference = (double *) R_alloc(n2, sizeof(double));
    double *p = (double *) R_alloc(n, sizeof(double));
    if (diagonal_only) memset(out, 0, (size_t) n2 * sizeof(double));
    size_t offset = 0;
    for (int i = 0; i < n; ++i) {
        if (counts[i] < 2) continue;
        R_CheckUserInterrupt();
        double *block = diagonal_only ? scratch : out + offset;
        int column_index = 0;
        for (int j = 0; j < n; ++j) {
            double probability = transition[(size_t) j * n + i];
            if (probability <= 0) continue;
            p[column_index] = probability;
            double *column = block + (size_t) column_index++ * n2;
            memset(column, 0, (size_t) n2 * sizeof(double));
            // This column stacks the output transition rows in row-wise order.
            for (R_xlen_t h = 0; h < k; ++h) {
                if (h > 0 && h % 32 == 0) R_CheckUserInterrupt();
                const double *left = values[h] + (size_t) i * n;
                const double *right = values[k - 1 - h] + j;
                for (int u = 0; u < n; ++u) {
                    for (int v = 0; v < n; ++v)
                        column[u * n + v] += left[u] * right[(size_t) v * n];
                }
            }
        }
        center_factor(block, n2, counts[i], p, pi[i], center, reference);
        if (diagonal_only) {
            for (int row = 0; row < n2; ++row) {
                long double sum = 0;
                for (int j = 0; j < counts[i]; ++j) {
                    double value = block[(size_t) j * n2 + row];
                    double square = value * value;
                    sum += square;
                }
                out[row] += (double) sum;
            }
        }
        offset += (size_t) counts[i] * n2;
    }
    UNPROTECT(1);
    return result;
}
