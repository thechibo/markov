#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/* R's column-major storage, including for the row-wise indexed Jacobian. */
#define AT(matrix, row, column, rows) ((matrix)[(row) + (size_t) (column) * (rows)])

static void matmul(const double *left, const double *right, double *out,
                   int rows, int inner, int cols, char trans_right)
{
    const int right_stride = trans_right == 'T' ? cols : inner;
    const double one = 1.0, zero = 0.0;
    F77_CALL(dgemm)("N", &trans_right, &rows, &cols, &inner, &one,
                    left, &rows, right, &right_stride, &zero, out, &rows FCONE FCONE);
}

static double *operational_powers(const double *p, const int *up, int n, int r, int time)
{
    const size_t cells = (size_t) r * r;
    if ((size_t) time > SIZE_MAX / cells / sizeof(double))
        Rf_error("The requested powers exceed the addressable size.");
    double *powers = (double *) R_alloc(cells * time, sizeof(double));
    memset(powers, 0, cells * sizeof(double));
    for (int i = 0; i < r; ++i) AT(powers, i, i, r) = 1.0;
    if (time == 1) return powers;

    double *q = powers + cells;
    for (int j = 0; j < r; ++j)
        for (int i = 0; i < r; ++i)
            AT(q, i, j, r) = AT(p, up[i], up[j], n);
    for (int h = 2; h < time; ++h) {
        R_CheckUserInterrupt();
        matmul(powers + (h - 1) * cells, q, powers + h * cells, r, r, r, 'N');
    }
    return powers;
}

static double matrix_variance(const double *p, const double *a, const double *pi,
                              const int *up, int n, int r, int time, const double *powers)
{
    const size_t cells = (size_t) r * r;
    double *gradient = (double *) R_alloc(cells, sizeof(double));
    double *left = (double *) R_alloc(r, sizeof(double));
    double *right = (double *) R_alloc(r, sizeof(double));
    double *derivatives = (double *) R_alloc(n, sizeof(double));
    memset(gradient, 0, cells * sizeof(double));
    for (int h = 0; h < time; ++h) {
        R_CheckUserInterrupt();
        const double *l = powers + h * cells;
        const double *z = powers + (time - 1 - h) * cells;
        for (int j = 0; j < r; ++j) {
            double alpha = 0.0, survival = 0.0;
            for (int i = 0; i < r; ++i) {
                alpha += a[up[i]] * AT(l, i, j, r);
                survival += AT(z, j, i, r);
            }
            left[j] = alpha;
            right[j] = survival;
        }
        for (int j = 0; j < r; ++j)
            for (int i = 0; i < r; ++i)
                AT(gradient, i, j, r) += left[i] * right[j];
    }

    long double variance = 0.0;
    for (int i = 0; i < r; ++i) {
        const int row = up[i];
        int mode = 0;
        memset(derivatives, 0, (size_t) n * sizeof(double));
        for (int j = 0; j < r; ++j) derivatives[up[j]] = AT(gradient, i, j, r);
        for (int j = 1; j < n; ++j)
            if (AT(p, row, j, n) > AT(p, row, mode, n)) mode = j;

        const double reference = derivatives[mode];
        const double root = sqrt(pi[row]);
        long double center = 0.0;
        for (int j = 0; j < n; ++j)
            center += AT(p, row, j, n) * (derivatives[j] - reference);
        for (int j = 0; j < n; ++j) {
            const double probability = AT(p, row, j, n);
            if (probability <= 0.0) continue;
            const double centered = (derivatives[j] - reference) - (double) center;
            const double weighted = centered * (sqrt(probability) / root);
            variance += weighted * weighted;
        }
    }
    return (double) variance;
}

static double component_variance(const double *p, const double *a, const double *pi,
                                 const int *up, int n, int r, int time, const double *powers)
{
    const int cells = r * r;
    if ((size_t) cells > SIZE_MAX / cells / sizeof(double))
        Rf_error("The requested component covariance exceeds the addressable size.");
    const size_t entries = (size_t) cells * cells;
    double *jacobian = (double *) R_alloc(entries, sizeof(double));
    double *product = (double *) R_alloc(entries, sizeof(double));
    double *covariance = (double *) R_alloc(entries, sizeof(double));
    double *block = (double *) R_alloc(cells, sizeof(double));
    double *scaled = (double *) R_alloc(n, sizeof(double));

    for (int u = 0; u < r; ++u) {
        R_CheckUserInterrupt();
        for (int v = 0; v < r; ++v) {
            const int column = u * r + v;
            for (int i = 0; i < r; ++i) {
                for (int j = 0; j < r; ++j) {
                    double derivative = 0.0;
                    for (int h = 0; h < time; ++h) {
                        const double *l = powers + (size_t) h * cells;
                        const double *z = powers + (size_t) (time - 1 - h) * cells;
                        derivative += AT(l, i, u, r) * AT(z, v, j, r);
                    }
                    AT(jacobian, i * r + j, column, cells) = derivative;
                }
            }
        }

        /* J Sigma by blocks, as in the sparse R multiplication. Diagonal
           terms retain probabilities leading outside the operational set. */
        const double root = sqrt(pi[up[u]]);
        for (int k = 0; k < n; ++k) scaled[k] = AT(p, up[u], k, n) / root;
        for (int v = 0; v < r; ++v) {
            const double destination = scaled[up[v]];
            long double diagonal = 0.0;
            for (int k = 0; k < n; ++k)
                if (k != up[v]) diagonal += destination * scaled[k];
            for (int k = 0; k < r; ++k)
                AT(block, k, v, r) = k == v ? (double) diagonal : -destination * scaled[up[k]];
        }
        matmul(jacobian + (size_t) u * r * cells, block,
               product + (size_t) u * r * cells, cells, r, r, 'N');
    }
    matmul(product, jacobian, covariance, cells, cells, cells, 'T');

    long double variance = 0.0;
    for (int j = 0; j < cells; ++j) {
        const double weight = a[up[j / r]];
        variance += weight * weight * AT(covariance, j, j, cells);
        long double pairs = 0.0;
        for (int i = 0; i < j; ++i)
            pairs += a[up[i / r]] * AT(covariance, j, i, cells);
        variance += 2.0 * weight * pairs;
    }
    return (double) variance;
}

/* The R wrapper validates the chain and obtains the same stationary weights
   as the package methods. This boundary checks sizes and indices before C. */
SEXP reliability_variance(SEXP transition, SEXP initial, SEXP stationary,
                          SEXP operational, SEXP steps, SEXP components)
{
    if (TYPEOF(transition) != REALSXP || !Rf_isMatrix(transition) ||
        TYPEOF(initial) != REALSXP || TYPEOF(stationary) != REALSXP ||
        TYPEOF(operational) != INTSXP)
        Rf_error("Invalid reliability variance inputs.");
    const int n = Rf_nrows(transition);
    const int time = Rf_asInteger(steps);
    if (n < 1 || n != Rf_ncols(transition) || XLENGTH(initial) != n ||
        XLENGTH(stationary) != n || XLENGTH(operational) > n || time < 0)
        Rf_error("Invalid reliability variance dimensions or horizon.");
    const int r = (int) XLENGTH(operational);
    if (r == 0 || r == n || time == 0) return Rf_ScalarReal(0.0);
    if (r > INT_MAX / r) Rf_error("Too many operational states.");
    int *up = (int *) R_alloc(r, sizeof(int));
    const double *pi = REAL(stationary);
    for (int i = 0; i < r; ++i) {
        const int index = INTEGER(operational)[i];
        if (index < 1 || index > n || (i > 0 && index <= up[i - 1] + 1))
            Rf_error("Invalid operational state indices.");
        up[i] = index - 1;
        if (!R_FINITE(pi[up[i]]) || pi[up[i]] <= 0.0)
            Rf_error("Operational states require positive finite stationary weights.");
    }
    const double *p = REAL(transition), *a = REAL(initial);
    double *powers = operational_powers(p, up, n, r, time);
    double variance = Rf_asLogical(components) == TRUE
        ? component_variance(p, a, pi, up, n, r, time, powers)
        : matrix_variance(p, a, pi, up, n, r, time, powers);
    return Rf_ScalarReal(variance);
}
