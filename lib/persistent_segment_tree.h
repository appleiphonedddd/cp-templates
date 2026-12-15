/* ============================================================
 * persistent_segment_tree.h — persistent segment tree (point add, range sum, every version kept)
 *
 *   PersistentSegmentTree p; persistent_tree_init(&p, n, expected_updates);   // positions 0..n-1, all zero
 *   int v0 = 0;                                   // root 0 = the all-zero version
 *   int v1 = persistent_tree_add(&p, v0, pos, delta);        // NEW version; v0 is unchanged
 *   persistent_tree_sum(&p, v1, l, r);                       // sum over [l, r) in version v1
 *   persistent_tree_get(&p, v1, pos);
 *   persistent_tree_kth(&p, va, vb, k);                      // see "range k-th" below
 *
 * Each update costs O(log n) time and creates O(log n) nodes (16 bytes each):
 * 2e5 updates on n = 2e5 use about 60 MB. Pass expected_updates to allocate
 * once (it still grows if you exceed it).
 *
 * ---------- Range k-th smallest, online (classic use) ----------
 *   compress a[] to 0..k-1, then
 *   root[0] = 0; root[i+1] = persistent_tree_add(&p, root[i], a[i], 1);
 *   k-th smallest (0-indexed) of a[l..r) = persistent_tree_kth(&p, root[l], root[r], k)
 *   how many a[l..r) are < x           = persistent_tree_sum(&p, root[r], 0, x) - persistent_tree_sum(&p, root[l], 0, x)
 * (wavelet_matrix.h answers the same static queries with far less memory; this one
 * also supports updates that create new versions, and "undo" for free.)
 *
 * Extending: for another monoid (max, min, ...), change the long long sum field and
 * the two places that combine children.
 * ============================================================ */
#ifndef CP_PERSISTENT_SEGMENT_TREE_H
#define CP_PERSISTENT_SEGMENT_TREE_H
#include "base.h"

typedef struct { int n, size, cap; int *lc, *rc; long long *sum; } PersistentSegmentTree;

static inline void persistent_tree_reserve_(PersistentSegmentTree *p, int need) {
    if (need <= p->cap) return;
    int c = p->cap ? p->cap : 16;
    while (c < need) c *= 2;
    p->lc = (int *)realloc(p->lc, sizeof(int) * (size_t)c);
    p->rc = (int *)realloc(p->rc, sizeof(int) * (size_t)c);
    p->sum = (long long *)realloc(p->sum, sizeof(long long) * (size_t)c);
    p->cap = c;
}
static inline void persistent_tree_init(PersistentSegmentTree *p, int n, int expected_updates) {
    p->n = n; p->size = 1; p->cap = 0;
    p->lc = p->rc = NULL; p->sum = NULL;
    int lg = 1; while ((1 << lg) < n) lg++;
    persistent_tree_reserve_(p, 1 + (expected_updates > 0 ? expected_updates : 1) * (lg + 1));
    p->lc[0] = p->rc[0] = 0; p->sum[0] = 0;   /* node 0: the shared empty tree */
}
/* returns the root of a new version: old version + delta at pos */
static inline int persistent_tree_add(PersistentSegmentTree *p, int root, int pos, long long delta) {
    CP_ASSERT(0 <= pos && pos < p->n, "persistent_tree_add: pos out of range");
    CP_ASSERT(0 <= root && root < p->size, "persistent_tree_add: not a valid version");
    int path[64], dir[64], depth = 0;
    int lo = 0, hi = p->n, v = root;
    while (hi - lo > 1) {
        int mid = lo + (hi - lo) / 2;
        path[depth] = v;
        if (pos < mid) { dir[depth++] = 0; v = p->lc[v]; hi = mid; }
        else { dir[depth++] = 1; v = p->rc[v]; lo = mid; }
    }
    persistent_tree_reserve_(p, p->size + depth + 1);
    int nv = p->size++;                          /* new leaf */
    p->lc[nv] = p->rc[nv] = 0; p->sum[nv] = p->sum[v] + delta;
    for (int d = depth - 1; d >= 0; d--) {       /* copy the path upwards */
        int u = path[d], w = p->size++;
        if (dir[d] == 0) { p->lc[w] = nv; p->rc[w] = p->rc[u]; }
        else { p->lc[w] = p->lc[u]; p->rc[w] = nv; }
        p->sum[w] = p->sum[u] + delta;
        nv = w;
    }
    return nv;
}
static long long persistent_tree_sum_(const PersistentSegmentTree *p, int v, int lo, int hi, int l, int r) {
    if (v == 0 || r <= lo || hi <= l) return 0;
    if (l <= lo && hi <= r) return p->sum[v];
    int mid = lo + (hi - lo) / 2;
    return persistent_tree_sum_(p, p->lc[v], lo, mid, l, r) + persistent_tree_sum_(p, p->rc[v], mid, hi, l, r);
}
static inline long long persistent_tree_sum(const PersistentSegmentTree *p, int root, int l, int r) {
    if (l >= r) return 0;
    return persistent_tree_sum_(p, root, 0, p->n, l, r);
}
static inline long long persistent_tree_get(const PersistentSegmentTree *p, int root, int pos) {
    int lo = 0, hi = p->n, v = root;
    while (hi - lo > 1 && v) {
        int mid = lo + (hi - lo) / 2;
        if (pos < mid) { v = p->lc[v]; hi = mid; } else { v = p->rc[v]; lo = mid; }
    }
    return p->sum[v];
}
/* smallest position x such that (sum over [0, x] in vb) - (same in va) > k,
 * i.e. the k-th (0-indexed) element of the multiset "vb minus va"; requires total > k */
static inline int persistent_tree_kth(const PersistentSegmentTree *p, int va, int vb, long long k) {
    CP_ASSERT(0 <= k && k < p->sum[vb] - p->sum[va], "persistent_tree_kth: k >= number of elements");
    int lo = 0, hi = p->n;
    while (hi - lo > 1) {
        int mid = lo + (hi - lo) / 2;
        long long left = p->sum[p->lc[vb]] - p->sum[p->lc[va]];
        if (k < left) { va = p->lc[va]; vb = p->lc[vb]; hi = mid; }
        else { k -= left; va = p->rc[va]; vb = p->rc[vb]; lo = mid; }
    }
    return lo;
}
static inline void persistent_tree_free(PersistentSegmentTree *p) { free(p->lc); free(p->rc); free(p->sum); }

#endif /* CP_PERSISTENT_SEGMENT_TREE_H */
