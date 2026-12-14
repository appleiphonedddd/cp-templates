/* ============================================================
 * fenwick.h — Fenwick tree (BIT): point add / prefix sum, 0-indexed API
 *
 *   BIT b; bit_init(&b, n);
 *   bit_add(&b, i, x);        // a[i] += x
 *   bit_sum(&b, r);           // a[0] + ... + a[r-1]
 *   bit_range(&b, l, r);      // a[l] + ... + a[r-1]
 *   bit_lower_bound(&b, w);   // smallest k with a[0..k] sum >= w (all elements >= 0)
 *
 * Typical uses: counting inversions, dynamic k-th smallest (with compression).
 * Range add + point query: use a BIT on the difference array
 * (add(l, x), add(r, -x), then the value at i is sum(i + 1)).
 * ============================================================ */
#ifndef CP_FENWICK_H
#define CP_FENWICK_H
#include "base.h"

typedef struct { ll *t; int n; } BIT;

static inline void bit_init(BIT *b, int n) {
    b->n = n;
    b->t = (ll *)calloc((size_t)n + 1, sizeof(ll));
}
/* O(n) construction from an array */
static inline void bit_build(BIT *b, const ll *a, int n) {
    bit_init(b, n);
    for (int i = 1; i <= n; i++) {
        b->t[i] += a[i - 1];
        int j = i + (i & -i);
        if (j <= n) b->t[j] += b->t[i];
    }
}
static inline void bit_add(BIT *b, int i, ll x) {
    CP_ASSERT(0 <= i && i < b->n, "bit_add: index out of range");
    for (i++; i <= b->n; i += i & -i) b->t[i] += x;
}
static inline ll bit_sum(const BIT *b, int r) {
    CP_ASSERT(0 <= r && r <= b->n, "bit_sum: r out of range");
    ll s = 0;
    for (; r > 0; r -= r & -r) s += b->t[r];
    return s;
}
static inline ll bit_range(const BIT *b, int l, int r) { return bit_sum(b, r) - bit_sum(b, l); }
static inline int bit_lower_bound(const BIT *b, ll w) {
    if (w <= 0) return 0;
    int pos = 0, step = 1;
    while (step * 2 <= b->n) step *= 2;
    for (; step; step >>= 1) {
        if (pos + step <= b->n && b->t[pos + step] < w) { pos += step; w -= b->t[pos]; }
    }
    return pos;   /* 0-indexed; returns n if the total sum is < w */
}
static inline void bit_free(BIT *b) { free(b->t); b->t = NULL; }

#endif /* CP_FENWICK_H */
