/* ============================================================
 * dsu.h — Disjoint Set Union (union-find), path compression + union by size
 *
 *   DSU d; dsu_init(&d, n);
 *   dsu_unite(&d, a, b);   // true if a merge actually happened
 *   dsu_same(&d, a, b);  dsu_size(&d, a);  d.comps (current number of components)
 *
 * Ideas for extending:
 *   - weighted DSU: add an ll *diff array and accumulate it inside find
 *   - per-set data (min, sum, ...): merge it into the new root inside unite
 * ============================================================ */
#ifndef CP_DSU_H
#define CP_DSU_H
#include "base.h"

typedef struct { int *p; int n, comps; } DSU;   /* p[x] < 0: x is a root and -p[x] is the set size */

static inline void dsu_init(DSU *d, int n) {
    d->n = n; d->comps = n;
    d->p = (int *)malloc(sizeof(int) * (size_t)(n > 0 ? n : 1));
    for (int i = 0; i < n; i++) d->p[i] = -1;
}
static inline int dsu_find(DSU *d, int x) {
    int r = x;
    while (d->p[r] >= 0) r = d->p[r];
    while (d->p[x] >= 0) { int nx = d->p[x]; d->p[x] = r; x = nx; }   /* iterative: no stack overflow */
    return r;
}
static inline bool dsu_unite(DSU *d, int a, int b) {
    a = dsu_find(d, a); b = dsu_find(d, b);
    if (a == b) return false;
    if (d->p[a] > d->p[b]) { int t = a; a = b; b = t; }   /* a is the larger set */
    d->p[a] += d->p[b];
    d->p[b] = a;
    d->comps--;
    return true;
}
static inline bool dsu_same(DSU *d, int a, int b) { return dsu_find(d, a) == dsu_find(d, b); }
static inline int dsu_size(DSU *d, int x) { return -d->p[dsu_find(d, x)]; }
static inline void dsu_free(DSU *d) { free(d->p); d->p = NULL; }

#endif /* CP_DSU_H */
