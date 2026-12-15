/* ============================================================
 * sparse_table.h — static range queries in O(1) after O(n log n) build
 *
 * Works for any IDEMPOTENT associative op: min, max, gcd, bitwise and / or.
 * (Not for sum: use prefix sums or a Fenwick tree.) The array cannot change.
 *
 *   DEFINE_SPARSE_TABLE(Name, T, op)       // op: T op(T, T)
 *   Name st; Name_init(&st, a, n);
 *   Name_query(&st, l, r);                 // op over a[l, r), requires l < r
 *
 * Predefined: SparseTableMin / SparseTableMax for long long, SparseTableMinInt / SparseTableMaxInt for int.
 * Memory is n * (log2(n) + 1) elements: for n = 1e6 that is 168 MB with long long but
 * 84 MB with int, so prefer the int versions when values fit. If memory is
 * still too tight, use a segment tree (O(n) memory, O(log n) per query).
 * Custom example:
 *   static inline long long gcd_op(long long a, long long b) { return gcd(a, b); }   // needs number_theory.h
 *   DEFINE_SPARSE_TABLE(SparseGcd, long long, gcd_op)
 * ============================================================ */
#ifndef CP_SPARSE_TABLE_H
#define CP_SPARSE_TABLE_H
#include "base.h"

#define DEFINE_SPARSE_TABLE(Name, T, op)                                           \
    typedef struct { int n, LOG; T *t; int *lg; } Name;                            \
    static inline void Name##_init(Name *s, const T *a, int n) {                   \
        s->n = n;                                                                  \
        s->lg = (int *)malloc(sizeof(int) * (size_t)(n + 2));                      \
        s->lg[0] = s->lg[1] = 0;                                                   \
        for (int i = 2; i <= n; i++) s->lg[i] = s->lg[i / 2] + 1;                  \
        s->LOG = s->lg[n > 0 ? n : 1] + 1;                                         \
        s->t = (T *)malloc(sizeof(T) * (size_t)s->LOG * (size_t)(n > 0 ? n : 1));  \
        for (int i = 0; i < n; i++) s->t[i] = a[i];                                \
        for (int k = 1; k < s->LOG; k++)                                           \
            for (int i = 0; i + (1 << k) <= n; i++)                                \
                s->t[k * n + i] = op(s->t[(k - 1) * n + i], s->t[(k - 1) * n + i + (1 << (k - 1))]); \
    }                                                                              \
    static inline T Name##_query(const Name *s, int l, int r) {                    \
        CP_ASSERT(0 <= l && l < r && r <= s->n, #Name "_query: need 0 <= l < r <= n"); \
        int k = s->lg[r - l];                                                      \
        return op(s->t[k * s->n + l], s->t[k * s->n + r - (1 << k)]);              \
    }                                                                              \
    static inline void Name##_free(Name *s) { free(s->t); free(s->lg); }

static inline int min_int_st_(int a, int b) { return a < b ? a : b; }
static inline int max_int_st_(int a, int b) { return a > b ? a : b; }
DEFINE_SPARSE_TABLE(SparseTableMin, long long, minimum)
DEFINE_SPARSE_TABLE(SparseTableMax, long long, maximum)
DEFINE_SPARSE_TABLE(SparseTableMinInt, int, min_int_st_)
DEFINE_SPARSE_TABLE(SparseTableMaxInt, int, max_int_st_)

#endif /* CP_SPARSE_TABLE_H */
