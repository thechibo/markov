#define USE_FC_LEN_T
#include "markov.h"
#include <R.h>
#include <R_ext/BLAS.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <string.h>

#ifndef BLAS_INT
# define BLAS_INT int
#endif
#ifndef FCONE
# define FCONE
#endif

static void multiply(int n, const double *a, const double *b, double *out)
{
    const double one = 1.0, zero = 0.0;
    const BLAS_INT size = n;
    F77_CALL(dgemm)("N", "N", &size, &size, &size, &one, a, &size, b, &size,
                   &zero, out, &size FCONE FCONE);
}

static int all_finite(const double *values, R_xlen_t length)
{
    for (R_xlen_t i = 0; i < length; ++i) {
        if (!R_FINITE(values[i])) return 0;
    }
    return 1;
}

static int first_power(const double *x, int n, double k, double *out, int batch)
{
    const size_t count = (size_t) n * n;
    const size_t bytes = count * sizeof(double);
    if (k == 0) {
        memset(out, 0, bytes);
        for (int i = 0; i < n; ++i) out[(size_t) i * (n + 1U)] = 1.0;
        return 1;
    }
    if (k == 1) {
        memcpy(out, x, bytes);
        return 1;
    }

    double *square = (double *) R_alloc(count, sizeof(double));
    double *square_work = (double *) R_alloc(count, sizeof(double));
    double *product = out;
    double *product_work = (double *) R_alloc(count, sizeof(double));
    const double *base = x;
    int initialized = 0;
    while (k >= 1) {
        double half = floor(k / 2);
        if (k != 2 * half) {
            if (initialized) {
                multiply(n, product, base, product_work);
                if (batch && !all_finite(product_work, count)) return 0;
                double *tmp = product;
                product = product_work;
                product_work = tmp;
            } else {
                memcpy(product, base, bytes);
                initialized = 1;
            }
        }
        k = half;
        if (k >= 1) {
            R_CheckUserInterrupt();
            multiply(n, base, base, square);
            if (batch && !all_finite(square, count)) return 0;
            double *used = square;
            base = used;
            square = square_work;
            square_work = used;
        }
    }
    if (product != out) memcpy(out, product, bytes);
    return 1;
}

static double exponent_at(SEXP k, R_xlen_t i)
{
    if (TYPEOF(k) == REALSXP) return REAL_ELT(k, i);
    int value = INTEGER_ELT(k, i);
    return value == NA_INTEGER ? NA_REAL : (double) value;
}

static int use_native_power(SEXP x, SEXP k)
{
    if ((TYPEOF(x) != REALSXP && TYPEOF(x) != INTSXP && TYPEOF(x) != LGLSXP) ||
        (TYPEOF(k) != REALSXP && TYPEOF(k) != INTSXP) ||
        Rf_isObject(k) || Rf_getAttrib(k, R_DimSymbol) != R_NilValue)
        return 0;

    if (Rf_isObject(x)) {
        SEXP expected = PROTECT(Rf_allocVector(STRSXP, 2));
        SET_STRING_ELT(expected, 0, Rf_mkChar("StochMat"));
        SET_STRING_ELT(expected, 1, Rf_mkChar("matrix"));
        int standard = R_compute_identical(Rf_getAttrib(x, R_ClassSymbol), expected, 0);
        UNPROTECT(1);
        if (!standard) return 0;
    }

    SEXP matprod = Rf_GetOption1(Rf_install("matprod"));
    SEXP expected = PROTECT(Rf_mkString("default"));
    int standard = R_compute_identical(matprod, expected, 0);
    UNPROTECT(1);
    return standard;
}

static void invalid_scalar_exponent(void)
{
    Rf_error("`k` must be a single nonnegative integer exponent.");
}

static SEXP matrix_power(SEXP x, SEXP k, int batch)
{
    if (batch && !use_native_power(x, k)) return R_NilValue;
    if (!batch && ((TYPEOF(k) != REALSXP && TYPEOF(k) != INTSXP) ||
                   Rf_isObject(k) || Rf_getAttrib(k, R_DimSymbol) != R_NilValue ||
                   XLENGTH(k) != 1))
        invalid_scalar_exponent();
    const R_xlen_t length = XLENGTH(k);

    double previous = 0;
    for (R_xlen_t i = 0; i < length; ++i) {
        double step = exponent_at(k, i);
        if (!R_FINITE(step) || step < 0 || step != floor(step) ||
            (i > 0 && step - previous != 1)) {
            if (batch) return R_NilValue;
            invalid_scalar_exponent();
        }
        previous = step;
    }

    if (!Rf_isMatrix(x) || Rf_nrows(x) == 0 || Rf_nrows(x) != Rf_ncols(x) ||
        (TYPEOF(x) != REALSXP && TYPEOF(x) != INTSXP && TYPEOF(x) != LGLSXP))
        Rf_error("`x` must be a nonempty square numeric matrix for native exponentiation.");
    const int n = Rf_nrows(x);
    SEXP labels = Rf_getAttrib(x, R_DimNamesSymbol);
    SEXP input = PROTECT(Rf_coerceVector(x, REALSXP));
    const double *values = REAL(input);
    if (!all_finite(values, XLENGTH(input)))
        Rf_error("The transition-power matrix contains a nonfinite entry.");

    SEXP result = PROTECT(batch ? Rf_allocVector(VECSXP, length) : R_NilValue);
    const double *last = NULL;
    for (R_xlen_t i = 0; i < length; ++i) {
        R_CheckUserInterrupt();
        SEXP power = PROTECT(Rf_allocMatrix(REALSXP, n, n));
        double step = exponent_at(k, i);
        int finite;
        if (i == 0 || step == 1) {
            finite = first_power(values, n, step, REAL(power), batch);
        } else {
            multiply(n, last, values, REAL(power));
            finite = all_finite(REAL(power), XLENGTH(power));
        }
        // Ppower() retains R's multiplication behavior after an overflow.
        if (!finite) {
            UNPROTECT(3);
            return R_NilValue;
        }
        if (labels != R_NilValue) Rf_setAttrib(power, R_DimNamesSymbol, labels);
        if (!batch) {
            UNPROTECT(3);
            return power;
        }
        SET_VECTOR_ELT(result, i, power);
        last = REAL(power);
        UNPROTECT(1);
    }
    UNPROTECT(2);
    return result;
}

SEXP markov_matrix_power(SEXP x, SEXP k, SEXP list_result)
{
    return matrix_power(x, k, Rf_asLogical(list_result));
}

SEXP markov_scalar_matrix_power(SEXP x, SEXP k)
{
    if (!Rf_isVectorAtomic(k) || XLENGTH(k) != 1)
        return R_NilValue;
    return matrix_power(x, k, 1);
}

static int probabilities_sum_to_one(const double *x, int n, int stride, double tolerance)
{
    long double total = 0;
    for (int i = 0; i < n; ++i) {
        double p = x[(size_t) i * stride];
        if (!R_FINITE(p) || p < 0) return 0;
        total += p;
    }
    return fabs((double) total - 1.0) <= tolerance;
}

static int ordinary_labels(SEXP transition, SEXP initial)
{
    SEXP labels = Rf_getAttrib(transition, R_DimNamesSymbol);
    SEXP rows = labels == R_NilValue ? R_NilValue : VECTOR_ELT(labels, 0);
    SEXP cols = labels == R_NilValue ? R_NilValue : VECTOR_ELT(labels, 1);
    SEXP names = Rf_getAttrib(initial, R_NamesSymbol);
    if (!R_compute_identical(rows, cols, 0) ||
        (names != R_NilValue && !R_compute_identical(rows, names, 0))) return 0;
    if (rows != R_NilValue) {
        for (R_xlen_t i = 0; i < XLENGTH(rows); ++i) {
            SEXP name = STRING_ELT(rows, i);
            if (name == NA_STRING || LENGTH(name) == 0) return 0;
        }
        if (Rf_any_duplicated(rows, FALSE)) return 0;
    }
    return 1;
}

static void advance(int n, const double *matrix, const double *row, double *out)
{
    if (n <= 8) {
        for (int j = 0; j < n; ++j) {
            const double *column = matrix + (size_t) j * n;
            double value = 0;
            for (int i = 0; i < n; ++i) value += row[i] * column[i];
            out[j] = value;
        }
    } else {
        const BLAS_INT size = n, stride = 1;
        const double one = 1.0, zero = 0.0;
        F77_CALL(dgemv)("T", &size, &size, &one, matrix, &size, row, &stride,
                        &zero, out, &stride FCONE);
    }
}

static void normalize_rows(double *matrix, int n)
{
    for (int i = 0; i < n; ++i) {
        long double total = 0;
        for (int j = 0; j < n; ++j) total += matrix[(size_t) j * n + i];
        double divisor = (double) total;
        for (int j = 0; j < n; ++j) matrix[(size_t) j * n + i] /= divisor;
    }
}

/* Handle normalized plain matrices with ordered numeric inputs. R handles
   normalization, label assignment, and irregular inputs when we return NULL. */
SEXP markov_operational_curve(SEXP x, SEXP initial, SEXP up, SEXP time, SEXP survival)
{
    int reliability = Rf_asLogical(survival);
    if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x) ||
        TYPEOF(initial) != REALSXP || Rf_getAttrib(initial, R_DimSymbol) != R_NilValue ||
        (TYPEOF(up) != REALSXP && TYPEOF(up) != INTSXP) ||
        (TYPEOF(time) != REALSXP && TYPEOF(time) != INTSXP) ||
        Rf_getAttrib(up, R_DimSymbol) != R_NilValue ||
        Rf_getAttrib(time, R_DimSymbol) != R_NilValue) return R_NilValue;

    int n = Rf_nrows(x);
    R_xlen_t length = XLENGTH(time), selected = XLENGTH(up);
    if (n < 1 || n != Rf_ncols(x) || XLENGTH(initial) != n ||
        selected > n || length == 0 || !ordinary_labels(x, initial)) return R_NilValue;
    const double *P = REAL(x), *a = REAL(initial);
    int count = (int) selected, last = 0;
    int *states = (int *) R_alloc(count, sizeof(int));
    for (int i = 0; i < count; ++i) {
        double index = exponent_at(up, i);
        if (!R_FINITE(index) || index <= last || index > n || index != floor(index))
            return R_NilValue;
        last = (int) index;
        states[i] = last - 1;
    }
    last = 0;
    int max_gap = 0;
    for (R_xlen_t i = 0; i < length; ++i) {
        double step = exponent_at(time, i);
        if (!R_FINITE(step) || step < (reliability ? 0 : 1) || step > INT_MAX ||
            (reliability && step == INT_MAX) || step != floor(step) ||
            (i > 0 && step <= last)) return R_NilValue;
        int gap = (int) step - last;
        if (gap > max_gap) max_gap = gap;
        last = (int) step;
    }

    /* Budget row-sum roundoff across the requested steps. Larger errors
       use the R path, which normalizes the probabilities before powering. */
    double row_tolerance = DBL_EPSILON / (2.0 * (last > 0 ? last : 1));
    if (!probabilities_sum_to_one(a, n, 1, DBL_EPSILON / 2.0)) return R_NilValue;
    for (int i = 0; i < n; ++i) {
        if (!probabilities_sum_to_one(P + i, n, n, row_tolerance)) return R_NilValue;
    }

    SEXP result = PROTECT(Rf_allocVector(REALSXP, length));
    double *out = REAL(result);
    if (count == 0 || count == n) {
        for (R_xlen_t i = 0; i < length; ++i) out[i] = count == n ? 1 : 0;
        UNPROTECT(1);
        return result;
    }

    int size = reliability ? count : n;
    double *current = (double *) R_alloc(size, sizeof(double));
    double *next = (double *) R_alloc(size, sizeof(double));
    const double *powers[sizeof(int) * CHAR_BIT];
    if (reliability) {
        double *Q = (double *) R_alloc((size_t) size * size, sizeof(double));
        for (int j = 0; j < size; ++j) {
            current[j] = a[states[j]];
            for (int i = 0; i < size; ++i)
                Q[(size_t) j * size + i] = P[(size_t) states[j] * n + states[i]];
        }
        powers[0] = Q;
    } else {
        memcpy(current, a, (size_t) n * sizeof(double));
        powers[0] = P;
    }
    for (int j = 1; (max_gap /= 2) > 0; ++j) {
        R_CheckUserInterrupt();
        double *square = (double *) R_alloc((size_t) size * size, sizeof(double));
        multiply(size, powers[j - 1], powers[j - 1], square);
        if (!reliability) normalize_rows(square, size);
        powers[j] = square;
    }

    last = 0;
    for (R_xlen_t i = 0; i < length; ++i) {
        if (i % 1024 == 0) R_CheckUserInterrupt();
        int step = (int) exponent_at(time, i);
        for (int j = 0, gap = step - last; gap > 0; ++j, gap /= 2) {
            if (gap % 2 == 0) continue;
            advance(size, powers[j], current, next);
            double *previous = current;
            current = next;
            next = previous;
        }
        long double total = 0;
        for (int j = 0; j < count; ++j) total += current[reliability ? j : states[j]];
        out[i] = (double) total;
        last = step;
    }
    UNPROTECT(1);
    return result;
}
