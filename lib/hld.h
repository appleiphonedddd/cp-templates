/* ============================================================
 * hld.h — heavy-light decomposition
 *
 * O(n) memory (binary lifting needs n log n), O(log n) per query, and it
 * turns paths and subtrees into ranges of an array:
 *   HLD h; hld_init(&h, &g, root);              // g: undirected, connected tree
 *   hld_lca(&h, u, v);  hld_distance(&h, u, v);  hld_weighted_distance(&h, u, v);
 *   hld_kth_ancestor(&h, v, k);  hld_path_kth_vertex(&h, u, v, k);
 *   h.position[v]                                    // index of v in the HLD order (0..n-1)
 *   subtree of v = positions [h.position[v], h.position[v] + h.size[v])
 *   int ls[HLD_MAX_SEGMENTS], rs[HLD_MAX_SEGMENTS];
 *   int k = hld_path(&h, u, v, ls, rs, edge_mode);   // path u-v as k ranges [ls[i], rs[i])
 *     edge_mode = false: ranges cover every vertex on the path
 *     edge_mode = true : ranges cover the path's edges, each edge stored at its child vertex
 *   Put values in a segment tree at index h.position[v] to answer path / subtree queries.
 *
 * Non-commutative operations (e.g. composing functions along a path): the
 * ranges come in no particular order; handle the two halves of the path
 * separately if the order matters.
 * Iterative: safe for n = 2e5+ on a path graph.
 * ============================================================ */
#ifndef CP_HLD_H
#define CP_HLD_H
#include "base.h"
#include "graph.h"

typedef struct {
    int n;
    int *parent, *depth, *size, *heavy, *head, *position, *vertex_at;   /* vertex_at[position[v]] = v */
    long long *weighted_depth;
} HLD;

static inline void hld_init(HLD *h, const Graph *g, int root) {
    int n = g->n;
    h->n = n;
    h->parent = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->depth = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->size = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->heavy = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->head = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->position = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->vertex_at = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->weighted_depth = (long long *)malloc(sizeof(long long) * (size_t)(n + 1));
    int *order = h->vertex_at;                       /* reuse at[] as the BFS queue first */
    for (int i = 0; i < n; i++) { h->parent[i] = -2; h->heavy[i] = -1; h->size[i] = 1; }
    int head = 0, tail = 0;
    h->parent[root] = -1; h->depth[root] = 0; h->weighted_depth[root] = 0; order[tail++] = root;
    while (head < tail) {
        int v = order[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (h->parent[to] != -2) continue;
            h->parent[to] = v; h->depth[to] = h->depth[v] + 1; h->weighted_depth[to] = h->weighted_depth[v] + g->weight[k];
            order[tail++] = to;
        }
    }
    for (int i = tail - 1; i > 0; i--) {     /* sizes and heavy children, leaves first */
        int v = order[i], p = h->parent[v];
        h->size[p] += h->size[v];
    }
    for (int i = 1; i < tail; i++) {
        int v = order[i], p = h->parent[v];
        if (h->heavy[p] == -1 || h->size[v] > h->size[h->heavy[p]]) h->heavy[p] = v;
    }
    /* preorder DFS with an explicit stack, heavy child visited right after its parent */
    int *st = h->head;                        /* temporarily use head[] as the stack */
    int top = 0, cur = 0;
    int *hd = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    st[top++] = root; hd[root] = root;
    while (top) {
        int v = st[--top];
        h->position[v] = cur++;
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (to == h->parent[v] || to == h->heavy[v] || h->parent[to] != v) continue;
            hd[to] = to; st[top++] = to;      /* light child starts a new chain */
        }
        if (h->heavy[v] != -1) { hd[h->heavy[v]] = hd[v]; st[top++] = h->heavy[v]; }   /* popped next */
    }
    memcpy(h->head, hd, sizeof(int) * (size_t)n);
    free(hd);
    for (int v = 0; v < n; v++) h->vertex_at[h->position[v]] = v;
}
static inline int hld_lca(const HLD *h, int u, int v) {
    while (h->head[u] != h->head[v]) {
        if (h->depth[h->head[u]] > h->depth[h->head[v]]) u = h->parent[h->head[u]];
        else v = h->parent[h->head[v]];
    }
    return h->depth[u] < h->depth[v] ? u : v;
}
static inline int hld_distance(const HLD *h, int u, int v) { return h->depth[u] + h->depth[v] - 2 * h->depth[hld_lca(h, u, v)]; }
static inline long long hld_weighted_distance(const HLD *h, int u, int v) { return h->weighted_depth[u] + h->weighted_depth[v] - 2 * h->weighted_depth[hld_lca(h, u, v)]; }
static inline int hld_kth_ancestor(const HLD *h, int v, int k) {
    if (k > h->depth[v]) return -1;
    while (h->depth[v] - h->depth[h->head[v]] < k) {
        k -= h->depth[v] - h->depth[h->head[v]] + 1;
        v = h->parent[h->head[v]];
    }
    return h->vertex_at[h->position[v] - k];
}
static inline int hld_path_kth_vertex(const HLD *h, int u, int v, int k) {
    int w = hld_lca(h, u, v), du = h->depth[u] - h->depth[w], dv = h->depth[v] - h->depth[w];
    if (k > du + dv) return -1;
    if (k <= du) return hld_kth_ancestor(h, u, k);
    return hld_kth_ancestor(h, v, du + dv - k);
}
/* path u-v as ranges of positions; order of ranges is unspecified (fine for commutative ops).
 * ls / rs need HLD_MAX_SEGMENTS entries: a path crosses at most 2 log2(n) + 2 chains. */
#define HLD_MAX_SEGMENTS 64
static inline int hld_path(const HLD *h, int u, int v, int *ls, int *rs, bool edge_mode) {
    int k = 0;
    CP_ASSERT(0 <= u && u < h->n && 0 <= v && v < h->n, "hld_path: vertex out of range");
    while (h->head[u] != h->head[v]) {
        if (h->depth[h->head[u]] < h->depth[h->head[v]]) { int t = u; u = v; v = t; }
        CP_ASSERT(k + 1 < HLD_MAX_SEGMENTS, "hld_path: more than HLD_MAX_SEGMENTS ranges");
        ls[k] = h->position[h->head[u]]; rs[k] = h->position[u] + 1; k++;
        u = h->parent[h->head[u]];
    }
    if (h->depth[u] > h->depth[v]) { int t = u; u = v; v = t; }   /* u is the LCA */
    int l = h->position[u] + (edge_mode ? 1 : 0), r = h->position[v] + 1;
    if (l < r) { ls[k] = l; rs[k] = r; k++; }
    return k;
}
static inline void hld_free(HLD *h) {
    free(h->parent); free(h->depth); free(h->size); free(h->heavy);
    free(h->head); free(h->position); free(h->vertex_at); free(h->weighted_depth);
}

#endif /* CP_HLD_H */
