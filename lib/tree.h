/* ============================================================
 * tree.h — small tree utilities: weighted distances, diameter
 *
 *   Graph g; graph_build(&g, n, es, n - 1, false);   // undirected tree
 *   tree_distances(&g, src, dist, par);     // weighted distance from src (par may be NULL)
 *   long long d = tree_diameter(&g, &a, &b);   // weighted diameter (weights >= 0), endpoints a, b
 *   tree_bfs (in graph.h)               // parent / depth / BFS order for tree DP
 *
 * Bigger tree tools live in their own headers, so you only bundle what you use:
 *   lca.h  LCA by binary lifting, k-th ancestor, path k-th vertex, subtree sizes
 *   hld.h  heavy-light decomposition: path / subtree queries, LCA in O(n) memory
 *
 * Everything is iterative: no recursion, safe for n = 2e5+ on a path graph.
 * ============================================================ */
#ifndef CP_TREE_H
#define CP_TREE_H
#include "base.h"
#include "graph.h"

/* weighted distances from src in a tree (or forest: unreachable = -1); par may be NULL */
static inline void tree_distances(const Graph *g, int src, long long *dist, int *par) {
    int *st = (int *)malloc(sizeof(int) * (size_t)(g->n + 1));
    char *seen = (char *)calloc((size_t)g->n + 1, 1);
    for (int i = 0; i < g->n; i++) { dist[i] = -1; if (par) par[i] = -1; }
    int top = 0;
    st[top++] = src; seen[src] = 1; dist[src] = 0;
    while (top) {
        int v = st[--top];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (seen[to]) continue;
            seen[to] = 1; dist[to] = dist[v] + g->weight[k]; if (par) par[to] = v;
            st[top++] = to;
        }
    }
    free(st); free(seen);
}
/* diameter by double sweep (weights must be >= 0); endpoints go into *a, *b (may be NULL) */
static inline long long tree_diameter(const Graph *g, int *a, int *b) {
    long long *d = (long long *)malloc(sizeof(long long) * (size_t)(g->n + 1));
    tree_distances(g, 0, d, NULL);
    int x = 0;
    for (int i = 0; i < g->n; i++) if (d[i] > d[x]) x = i;
    tree_distances(g, x, d, NULL);
    int y = x;
    for (int i = 0; i < g->n; i++) if (d[i] > d[y]) y = i;
    long long res = d[y];
    if (a) *a = x;
    if (b) *b = y;
    free(d);
    return res;
}

#endif /* CP_TREE_H */
