#include "markov.h"
#include <R.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

/* Hash both 32-bit IDs without converting through character or double. */
static uint64_t pair_hash(int x, int y)
{
    uint64_t key = ((uint64_t) (uint32_t) x << 32) | (uint32_t) y;
    key = (key ^ (key >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    key = (key ^ (key >> 27)) * UINT64_C(0x94d049bb133111eb);
    return key ^ (key >> 31);
}

SEXP markov_group_pairs(SEXP x, SEXP y)
{
    R_xlen_t length = XLENGTH(x);
    if (TYPEOF(x) != INTSXP || TYPEOF(y) != INTSXP || XLENGTH(y) != length || length > INT_MAX)
        Rf_error("Expected equally long integer vectors of pair IDs.");
    int n = (int) length;
    if (n == 0) return Rf_allocVector(INTSXP, 0);

    // At most half of the table is occupied. A slot stores a one-based index.
    size_t capacity = 2;
    while (capacity / 2 < (size_t) n) {
        if (capacity > SIZE_MAX / 2 / sizeof(int)) Rf_error("Too many pairs to group.");
        capacity *= 2;
    }
    int *slots = (int *) R_alloc(capacity, sizeof(int));
    memset(slots, 0, capacity * sizeof(int));
    size_t mask = capacity - 1;

    SEXP result = PROTECT(Rf_allocVector(INTSXP, n));
    int *group = INTEGER(result);
    const int *left = INTEGER(x), *right = INTEGER(y);
    int count = 0;
    for (int i = 0; i < n; ++i) {
        if (i % 65536 == 0) R_CheckUserInterrupt();
        size_t slot = (size_t) pair_hash(left[i], right[i]) & mask;
        int first = slots[slot];
        while (first != 0 && (left[first - 1] != left[i] || right[first - 1] != right[i])) {
            slot = (slot + 1) & mask;
            first = slots[slot];
        }
        if (first == 0) {
            slots[slot] = i + 1;
            group[i] = ++count;
        } else {
            group[i] = group[first - 1];
        }
    }
    UNPROTECT(1);
    return result;
}
