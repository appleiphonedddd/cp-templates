/* ============================================================
 * lca.h — lowest common ancestor by binary lifting
 *
 *   LCA L; lca_init(&L, &g, root);
 *   lca(&L, u, v);            // lowest common ancestor
 *   lca_distance(&L, u, v);       // number of edges on the u-v path
 *   lca_weighted_distance(&L, u, v);      // sum of edge weights on the u-v path
 *   kth_ancestor(&L, v, k);   // -1 if k > depth
 *   path_kth_vertex(&L, u, v, k);    // k-th vertex on the path u -> v (k = 0 is u), -1 if too far
 *   subtree_sizes(&L, size);
 *   L.parent[v], L.depth[v], L.weighted_depth[v], L.order (BFS order from root)
 *
 * Memory: n * (log2 n + 5) ints, about 46 MB for n = 5e5. If that is too much,
 * or if you also need path / subtree queries, use hld.h (O(n) memory).
 * Iterative: safe for n = 2e5+ on a path graph.
 * ============================================================ */
#ifndef CP_LCA_H
#define CP_LCA_H
#include "base.h"
#include "graph.h"

typedef struct {
    int n, LOG;
    int *up;          /* up[v * LOG + k] = 2^k-th ancestor of v (root's is the root); vertex-major for cache */
    int *parent, *depth, *order;
    long long *weighted_depth;       /* weighted distance from the root */
} LCA;

static inline void lca_init(LCA *L, const Graph *g, int root) {
    int n = g->n;
    L->n = n; L->LOG = 1;
    while ((1 << L->LOG) < n) L->LOG++;
    L->parent = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    L->depth = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    L->order = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    L->weighted_depth = (long long *)malloc(sizeof(long long) * (size_t)(n + 1));
    L->up = (int *)malloc(sizeof(int) * (size_t)L->LOG * (size_t)(n + 1));
    for (int i = 0; i < n; i++) L->parent[i] = -2;
    int head = 0, tail = 0;
    L->parent[root] = -1; L->depth[root] = 0; L->weighted_depth[root] = 0; L->order[tail++] = root;
    while (head < tail) {
        int v = L->order[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (L->parent[to] != -2) continue;
            L->parent[to] = v; L->depth[to] = L->depth[v] + 1; L->weighted_depth[to] = L->weighted_depth[v] + g->weight[k];
            L->order[tail++] = to;
        }
    }
    const int LG = L->LOG;
    for (int i = 0; i < n; i++) {           /* BFS order: ancestors are filled before descendants */
        int v = L->order[i], *u = L->up + (size_t)v * LG;
        u[0] = L->parent[v] < 0 ? v : L->parent[v];
        for (int k = 1; k < LG; k++) u[k] = L->up[(size_t)u[k - 1] * LG + k - 1];
    }
}
static inline int kth_ancestor(const LCA *L, int v, int k) {
    if (k > L->depth[v]) return -1;
    for (int b = 0; k; b++, k >>= 1) if (k & 1) v = L->up[(size_t)v * L->LOG + b];
    return v;
}
static inline int lca(const LCA *L, int u, int v) {
    if (L->depth[u] < L->depth[v]) { int t = u; u = v; v = t; }
    u = kth_ancestor(L, u, L->depth[u] - L->depth[v]);
    if (u == v) return u;
    int b = 0;
    while ((1 << (b + 1)) <= L->depth[u]) b++;   /* no need to try jumps above the root */
    for (; b >= 0; b--) {
        int pu = L->up[(size_t)u * L->LOG + b], pv = L->up[(size_t)v * L->LOG + b];
        if (pu != pv) { u = pu; v = pv; }
    }
    return L->up[(size_t)u * L->LOG];
}
static inline int lca_distance(const LCA *L, int u, int v) { return L->depth[u] + L->depth[v] - 2 * L->depth[lca(L, u, v)]; }
static inline long long lca_weighted_distance(const LCA *L, int u, int v) { return L->weighted_depth[u] + L->weighted_depth[v] - 2 * L->weighted_depth[lca(L, u, v)]; }
static inline int path_kth_vertex(const LCA *L, int u, int v, int k) {
    int w = lca(L, u, v), du = L->depth[u] - L->depth[w], dv = L->depth[v] - L->depth[w];
    if (k > du + dv) return -1;
    if (k <= du) return kth_ancestor(L, u, k);
    return kth_ancestor(L, v, du + dv - k);
}
/* subtree sizes from the BFS order (size has length n) */
static inline void subtree_sizes(const LCA *L, int *size) {
    for (int i = 0; i < L->n; i++) size[i] = 1;
    for (int i = L->n - 1; i > 0; i--) size[L->parent[L->order[i]]] += size[L->order[i]];
}
static inline void lca_free(LCA *L) { free(L->up); free(L->parent); free(L->depth); free(L->order); free(L->weighted_depth); }

#endif /* CP_LCA_H */
