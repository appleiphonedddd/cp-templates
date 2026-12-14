/* ============================================================
 * tree.h — trees: LCA by binary lifting, k-th ancestor, distances,
 *          k-th vertex on a path, diameter, subtree sizes
 *
 *   Graph g; graph_build(&g, n, es, n - 1, false);   // undirected tree
 *   LCA L; lca_init(&L, &g, root);
 *   lca(&L, u, v);            // lowest common ancestor
 *   lca_dist(&L, u, v);       // number of edges on the u-v path
 *   lca_wdist(&L, u, v);      // sum of edge weights on the u-v path
 *   kth_ancestor(&L, v, k);   // -1 if k > depth
 *   path_kth(&L, u, v, k);    // k-th vertex on the path u -> v (k = 0 is u), -1 if too far
 *   L.parent[v], L.depth[v], L.wdepth[v], L.order (BFS order from root)
 *
 *   ll d = tree_diameter(&g, &a, &b);   // weighted diameter (weights >= 0), endpoints a, b
 *
 * Heavy-light decomposition: O(n) memory (binary lifting needs n log n),
 * O(log n) per query, and it also turns paths / subtrees into array ranges:
 *   HLD h; hld_init(&h, &g, root);
 *   hld_lca(&h, u, v);  hld_dist(&h, u, v);  hld_kth_ancestor(&h, v, k);  hld_path_kth(&h, u, v, k);
 *   h.pos[v]                          // index of v in the HLD order (0..n-1)
 *   subtree of v = positions [h.pos[v], h.pos[v] + h.size[v])
 *   int k = hld_path(&h, u, v, ls, rs, edge_mode);   // path u-v as k ranges [ls[i], rs[i])
 *     edge_mode = false: ranges cover every vertex on the path
 *     edge_mode = true : ranges cover the path's edges, each edge stored at its child vertex
 *   Put values in a segment tree at index h.pos[v] to answer path / subtree queries.
 *   (ls / rs need room for 2 * log2(n) + 2 entries; 64 is always enough for n <= 2^31.)
 *
 * Which one?  LCA struct: simplest, fastest k-th ancestor.  HLD: less memory,
 * and the right tool whenever you also need path or subtree queries.
 *
 * Everything is iterative: no recursion, safe for n = 2e5+ on a path graph.
 * ============================================================ */
#ifndef CP_TREE_H
#define CP_TREE_H
#include "base.h"
#include "graph.h"

typedef struct {
    int n, LOG;
    int *up;          /* up[v * LOG + k] = 2^k-th ancestor of v (root's is the root); vertex-major for cache */
    int *parent, *depth, *order;
    ll *wdepth;       /* weighted distance from the root */
} LCA;

static inline void lca_init(LCA *L, const Graph *g, int root) {
    int n = g->n;
    L->n = n; L->LOG = 1;
    while ((1 << L->LOG) < n) L->LOG++;
    L->parent = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    L->depth = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    L->order = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    L->wdepth = (ll *)malloc(sizeof(ll) * (size_t)(n + 1));
    L->up = (int *)malloc(sizeof(int) * (size_t)L->LOG * (size_t)(n + 1));
    for (int i = 0; i < n; i++) L->parent[i] = -2;
    int head = 0, tail = 0;
    L->parent[root] = -1; L->depth[root] = 0; L->wdepth[root] = 0; L->order[tail++] = root;
    while (head < tail) {
        int v = L->order[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (L->parent[to] != -2) continue;
            L->parent[to] = v; L->depth[to] = L->depth[v] + 1; L->wdepth[to] = L->wdepth[v] + g->w[k];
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
static inline int lca_dist(const LCA *L, int u, int v) { return L->depth[u] + L->depth[v] - 2 * L->depth[lca(L, u, v)]; }
static inline ll lca_wdist(const LCA *L, int u, int v) { return L->wdepth[u] + L->wdepth[v] - 2 * L->wdepth[lca(L, u, v)]; }
static inline int path_kth(const LCA *L, int u, int v, int k) {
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
static inline void lca_free(LCA *L) { free(L->up); free(L->parent); free(L->depth); free(L->order); free(L->wdepth); }

/* weighted distances from src in a tree (or forest: unreachable = -1); par may be NULL */
static inline void tree_dists(const Graph *g, int src, ll *dist, int *par) {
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
            seen[to] = 1; dist[to] = dist[v] + g->w[k]; if (par) par[to] = v;
            st[top++] = to;
        }
    }
    free(st); free(seen);
}
/* diameter by double sweep (weights must be >= 0); endpoints go into *a, *b (may be NULL) */
static inline ll tree_diameter(const Graph *g, int *a, int *b) {
    ll *d = (ll *)malloc(sizeof(ll) * (size_t)(g->n + 1));
    tree_dists(g, 0, d, NULL);
    int x = 0;
    for (int i = 0; i < g->n; i++) if (d[i] > d[x]) x = i;
    tree_dists(g, x, d, NULL);
    int y = x;
    for (int i = 0; i < g->n; i++) if (d[i] > d[y]) y = i;
    ll res = d[y];
    if (a) *a = x;
    if (b) *b = y;
    free(d);
    return res;
}

/* ---------- heavy-light decomposition ---------- */
typedef struct {
    int n;
    int *parent, *depth, *size, *heavy, *head, *pos, *at;   /* at[pos[v]] = v */
    ll *wdepth;
} HLD;

static inline void hld_init(HLD *h, const Graph *g, int root) {
    int n = g->n;
    h->n = n;
    h->parent = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->depth = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->size = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->heavy = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->head = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->pos = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->at = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    h->wdepth = (ll *)malloc(sizeof(ll) * (size_t)(n + 1));
    int *order = h->at;                       /* reuse at[] as the BFS queue first */
    for (int i = 0; i < n; i++) { h->parent[i] = -2; h->heavy[i] = -1; h->size[i] = 1; }
    int head = 0, tail = 0;
    h->parent[root] = -1; h->depth[root] = 0; h->wdepth[root] = 0; order[tail++] = root;
    while (head < tail) {
        int v = order[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (h->parent[to] != -2) continue;
            h->parent[to] = v; h->depth[to] = h->depth[v] + 1; h->wdepth[to] = h->wdepth[v] + g->w[k];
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
        h->pos[v] = cur++;
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (to == h->parent[v] || to == h->heavy[v] || h->parent[to] != v) continue;
            hd[to] = to; st[top++] = to;      /* light child starts a new chain */
        }
        if (h->heavy[v] != -1) { hd[h->heavy[v]] = hd[v]; st[top++] = h->heavy[v]; }   /* popped next */
    }
    memcpy(h->head, hd, sizeof(int) * (size_t)n);
    free(hd);
    for (int v = 0; v < n; v++) h->at[h->pos[v]] = v;
}
static inline int hld_lca(const HLD *h, int u, int v) {
    while (h->head[u] != h->head[v]) {
        if (h->depth[h->head[u]] > h->depth[h->head[v]]) u = h->parent[h->head[u]];
        else v = h->parent[h->head[v]];
    }
    return h->depth[u] < h->depth[v] ? u : v;
}
static inline int hld_dist(const HLD *h, int u, int v) { return h->depth[u] + h->depth[v] - 2 * h->depth[hld_lca(h, u, v)]; }
static inline ll hld_wdist(const HLD *h, int u, int v) { return h->wdepth[u] + h->wdepth[v] - 2 * h->wdepth[hld_lca(h, u, v)]; }
static inline int hld_kth_ancestor(const HLD *h, int v, int k) {
    if (k > h->depth[v]) return -1;
    while (h->depth[v] - h->depth[h->head[v]] < k) {
        k -= h->depth[v] - h->depth[h->head[v]] + 1;
        v = h->parent[h->head[v]];
    }
    return h->at[h->pos[v] - k];
}
static inline int hld_path_kth(const HLD *h, int u, int v, int k) {
    int w = hld_lca(h, u, v), du = h->depth[u] - h->depth[w], dv = h->depth[v] - h->depth[w];
    if (k > du + dv) return -1;
    if (k <= du) return hld_kth_ancestor(h, u, k);
    return hld_kth_ancestor(h, v, du + dv - k);
}
/* path u-v as ranges of positions; order of ranges is unspecified (fine for commutative ops) */
static inline int hld_path(const HLD *h, int u, int v, int *ls, int *rs, bool edge_mode) {
    int k = 0;
    while (h->head[u] != h->head[v]) {
        if (h->depth[h->head[u]] < h->depth[h->head[v]]) { int t = u; u = v; v = t; }
        ls[k] = h->pos[h->head[u]]; rs[k] = h->pos[u] + 1; k++;
        u = h->parent[h->head[u]];
    }
    if (h->depth[u] > h->depth[v]) { int t = u; u = v; v = t; }   /* u is the LCA */
    int l = h->pos[u] + (edge_mode ? 1 : 0), r = h->pos[v] + 1;
    if (l < r) { ls[k] = l; rs[k] = r; k++; }
    return k;
}
static inline void hld_free(HLD *h) {
    free(h->parent); free(h->depth); free(h->size); free(h->heavy);
    free(h->head); free(h->pos); free(h->at); free(h->wdepth);
}

#endif /* CP_TREE_H */
