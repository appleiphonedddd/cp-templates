/* ============================================================
 * union_find.h — Disjoint Set Union (union-find), path compression + union by size
 *
 *   UnionFind d; union_find_init(&d, n);
 *   union_find_unite(&d, a, b);   // true if a merge actually happened
 *   union_find_same(&d, a, b);  union_find_size(&d, a);  d.components (current number of components)
 *
 * Ideas for extending:
 *   - weighted UnionFind: add a long long *diff array and accumulate it inside find
 *   - per-set data (min, sum, ...): merge it into the new root inside unite
 * ============================================================ */
#ifndef CP_UNION_FIND_H
#define CP_UNION_FIND_H
#include "base.h"

typedef struct { int *p; int n, components; } UnionFind;   /* p[x] < 0: x is a root and -p[x] is the set size */

static inline void union_find_init(UnionFind *d, int n) {
    d->n = n; d->components = n;
    d->p = (int *)malloc(sizeof(int) * (size_t)(n > 0 ? n : 1));
    for (int i = 0; i < n; i++) d->p[i] = -1;
}
static inline int union_find_root(UnionFind *d, int x) {
    int r = x;
    while (d->p[r] >= 0) r = d->p[r];
    while (d->p[x] >= 0) { int nx = d->p[x]; d->p[x] = r; x = nx; }   /* iterative: no stack overflow */
    return r;
}
static inline bool union_find_unite(UnionFind *d, int a, int b) {
    a = union_find_root(d, a); b = union_find_root(d, b);
    if (a == b) return false;
    if (d->p[a] > d->p[b]) { int t = a; a = b; b = t; }   /* a is the larger set */
    d->p[a] += d->p[b];
    d->p[b] = a;
    d->components--;
    return true;
}
static inline bool union_find_same(UnionFind *d, int a, int b) { return union_find_root(d, a) == union_find_root(d, b); }
static inline int union_find_size(UnionFind *d, int x) { return -d->p[union_find_root(d, x)]; }
static inline void union_find_free(UnionFind *d) { free(d->p); d->p = NULL; }

#endif /* CP_UNION_FIND_H */
