/* ============================================================
 * fenwick_tree.h — Fenwick tree (binary indexed tree): point add / prefix sum, 0-indexed API
 *
 *   FenwickTree b; fenwick_init(&b, n);
 *   fenwick_add(&b, i, x);        // a[i] += x
 *   fenwick_prefix_sum(&b, r);           // a[0] + ... + a[r-1]
 *   fenwick_range_sum(&b, l, r);      // a[l] + ... + a[r-1]
 *   fenwick_lower_bound(&b, w);   // smallest k with a[0..k] sum >= w (all elements >= 0)
 *
 * Typical uses: counting inversions, dynamic k-th smallest (with compression).
 * Range add + point query: use a FenwickTree on the difference array
 * (add(l, x), add(r, -x), then the value at i is sum(i + 1)).
 * ============================================================ */
#ifndef CP_FENWICK_TREE_H
#define CP_FENWICK_TREE_H
#include "base.h"

typedef struct { long long *t; int n; } FenwickTree;

static inline void fenwick_init(FenwickTree *b, int n) {
    b->n = n;
    b->t = (long long *)calloc((size_t)n + 1, sizeof(long long));
}
/* O(n) construction from an array */
static inline void fenwick_build(FenwickTree *b, const long long *a, int n) {
    fenwick_init(b, n);
    for (int i = 1; i <= n; i++) {
        b->t[i] += a[i - 1];
        int j = i + (i & -i);
        if (j <= n) b->t[j] += b->t[i];
    }
}
static inline void fenwick_add(FenwickTree *b, int i, long long x) {
    CP_ASSERT(0 <= i && i < b->n, "fenwick_add: index out of range");
    for (i++; i <= b->n; i += i & -i) b->t[i] += x;
}
static inline long long fenwick_prefix_sum(const FenwickTree *b, int r) {
    CP_ASSERT(0 <= r && r <= b->n, "fenwick_prefix_sum: r out of range");
    long long s = 0;
    for (; r > 0; r -= r & -r) s += b->t[r];
    return s;
}
static inline long long fenwick_range_sum(const FenwickTree *b, int l, int r) { return fenwick_prefix_sum(b, r) - fenwick_prefix_sum(b, l); }
static inline int fenwick_lower_bound(const FenwickTree *b, long long w) {
    if (w <= 0) return 0;
    int pos = 0, step = 1;
    while (step * 2 <= b->n) step *= 2;
    for (; step; step >>= 1) {
        if (pos + step <= b->n && b->t[pos + step] < w) { pos += step; w -= b->t[pos]; }
    }
    return pos;   /* 0-indexed; returns n if the total sum is < w */
}
static inline void fenwick_free(FenwickTree *b) { free(b->t); b->t = NULL; }

#endif /* CP_FENWICK_TREE_H */
