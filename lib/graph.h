/* ============================================================
 * graph.h — graphs: CSR adjacency + BFS / Dijkstra / 0-1 BFS /
 *           Bellman-Ford / topological sort / tree parent & depth
 *
 *   Edge *es = read_edges(m, true, true);        // m lines "u v w", 1-indexed in the input
 *   Graph g; graph_build(&g, n, es, m, false);   // false = undirected
 *
 *   Or by hand (read into variables first: see the warning in base.h):
 *     int u = read_int() - 1, v = read_int() - 1;
 *     es[i] = make_edge(u, v, read_long_long());
 *
 *   Neighbors of v:
 *     for (int k = g.start[v]; k < g.start[v + 1]; k++) { int to = g.to[k]; long long w = g.weight[k]; }
 *   or with the macro:  FOR_EACH_EDGE(k, g, v) { ... g.to[k] ... }
 *
 * CSR is much faster than "one vector per vertex": memory is contiguous,
 * and it is also the least code to write in C.
 * ============================================================ */
#ifndef CP_GRAPH_H
#define CP_GRAPH_H
#include "base.h"
#include "heap.h"

typedef struct { int u, v; long long weight; } Edge;
typedef struct { int n, m; int *start, *to, *edge_id; long long *weight; } Graph;   /* edge_id[k] = original edge index */

#define FOR_EACH_EDGE(k, g, v) for (int k = (g).start[v]; k < (g).start[(v) + 1]; k++)

static inline Edge make_edge(int u, int v, long long w) { Edge e; e.u = u; e.v = v; e.weight = w; return e; }

/* Read m edges "u v" (weighted = false, w = 1) or "u v w" in input order.
 * one_indexed = true subtracts 1 from u and v. Returns a malloc'd array. */
static inline Edge *read_edges(int m, bool one_indexed, bool weighted) {
    Edge *es = (Edge *)malloc(sizeof(Edge) * (size_t)(m + 1));
    for (int i = 0; i < m; i++) {
        int u = read_int();
        int v = read_int();
        long long w = weighted ? read_long_long() : 1;
        if (one_indexed) { u--; v--; }
        es[i] = make_edge(u, v, w);
    }
    return es;
}

static inline void graph_build(Graph *g, int n, const Edge *es, int m, bool directed) {
    int tot = directed ? m : 2 * m;
    g->n = n; g->m = tot;
    g->start = (int *)calloc((size_t)n + 2, sizeof(int));
    g->to = (int *)malloc(sizeof(int) * (size_t)(tot + 1));
    g->edge_id = (int *)malloc(sizeof(int) * (size_t)(tot + 1));
    g->weight = (long long *)malloc(sizeof(long long) * (size_t)(tot + 1));
    for (int i = 0; i < m; i++) { g->start[es[i].u + 1]++; if (!directed) g->start[es[i].v + 1]++; }
    for (int i = 0; i < n; i++) g->start[i + 1] += g->start[i];
    int *pos = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    memcpy(pos, g->start, sizeof(int) * (size_t)(n + 1));
    for (int i = 0; i < m; i++) {
        int k = pos[es[i].u]++; g->to[k] = es[i].v; g->weight[k] = es[i].weight; g->edge_id[k] = i;
        if (!directed) { k = pos[es[i].v]++; g->to[k] = es[i].u; g->weight[k] = es[i].weight; g->edge_id[k] = i; }
    }
    free(pos);
}
static inline int graph_degree(const Graph *g, int v) { return g->start[v + 1] - g->start[v]; }
static inline void graph_free(Graph *g) { free(g->start); free(g->to); free(g->edge_id); free(g->weight); }

/* BFS (unweighted shortest paths): dist[v] = -1 if unreachable.
 * order receives the visiting order (may be NULL). */
static inline void bfs(const Graph *g, int src, int *dist, int *order) {
    int *q = (int *)malloc(sizeof(int) * (size_t)(g->n + 1));
    for (int i = 0; i < g->n; i++) dist[i] = -1;
    int head = 0, tail = 0;
    dist[src] = 0; q[tail++] = src;
    while (head < tail) {
        int v = q[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (dist[to] == -1) { dist[to] = dist[v] + 1; q[tail++] = to; }
        }
    }
    if (order) memcpy(order, q, sizeof(int) * (size_t)tail);
    free(q);
}

/* multi-source BFS: every vertex in srcs starts at distance 0 */
static inline void bfs_multi_source(const Graph *g, const int *srcs, int ns, int *dist) {
    int *q = (int *)malloc(sizeof(int) * (size_t)(g->n + 1));
    for (int i = 0; i < g->n; i++) dist[i] = -1;
    int head = 0, tail = 0;
    for (int i = 0; i < ns; i++) if (dist[srcs[i]] == -1) { dist[srcs[i]] = 0; q[tail++] = srcs[i]; }
    while (head < tail) {
        int v = q[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (dist[to] == -1) { dist[to] = dist[v] + 1; q[tail++] = to; }
        }
    }
    free(q);
}

/* Dijkstra (non-negative weights): dist[v] = LONG_LONG_INFINITY if unreachable.
 * prev may be NULL; otherwise it records predecessors for path restoration. */
static inline void dijkstra(const Graph *g, int src, long long *dist, int *prev) {
    for (int i = 0; i < g->n; i++) { dist[i] = LONG_LONG_INFINITY; if (prev) prev[i] = -1; }
    HeapDistanceVertex h = {NULL, 0, 0};
    dist[src] = 0;
    HeapDistanceVertex_push(&h, make_distance_vertex(0, src));
    while (h.n) {
        DistanceVertex cur = HeapDistanceVertex_pop(&h);
        if (cur.distance != dist[cur.vertex]) continue;   /* stale entry */
        int v = cur.vertex;
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            long long nd = cur.distance + g->weight[k];
            if (nd < dist[to]) {
                dist[to] = nd;
                if (prev) prev[to] = v;
                HeapDistanceVertex_push(&h, make_distance_vertex(nd, to));
            }
        }
    }
    HeapDistanceVertex_free(&h);
}

/* rebuild the src -> t path from prev into path; returns its length (0 if unreachable) */
static inline int restore_path(const int *prev, int src, int t, int *path) {
    int len = 0;
    for (int v = t; v != -1; v = prev[v]) path[len++] = v;
    if (path[len - 1] != src) return 0;
    for (int i = 0, j = len - 1; i < j; i++, j--) swap_int(&path[i], &path[j]);
    return len;
}

/* 0-1 BFS: every edge weight is 0 or 1 */
static inline void zero_one_bfs(const Graph *g, int src, long long *dist) {
    int cap = 2 * (2 * g->n + g->m + 2);   /* each dist drops at most twice; room on both ends */
    int *dq = (int *)malloc(sizeof(int) * (size_t)cap);
    int head = cap / 2, tail = cap / 2;
    for (int i = 0; i < g->n; i++) dist[i] = LONG_LONG_INFINITY;
    dist[src] = 0; dq[tail++] = src;
    while (head < tail) {
        int v = dq[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            long long nd = dist[v] + g->weight[k];
            if (nd < dist[to]) {
                dist[to] = nd;
                if (g->weight[k] == 0) dq[--head] = to; else dq[tail++] = to;
            }
        }
    }
    free(dq);
}

/* Bellman-Ford on a DIRECTED edge list (negative weights allowed), O(nm).
 *   dist[v] = LONG_LONG_INFINITY   unreachable
 *   dist[v] = -LONG_LONG_INFINITY  can be made arbitrarily small (a negative cycle reaches it)
 * Returns true if some negative cycle is reachable from src.
 * For an undirected graph, add each edge in both directions (any negative
 * undirected edge is itself a negative cycle). */
static inline bool bellman_ford(int n, const Edge *es, int m, int src, long long *dist) {
    for (int i = 0; i < n; i++) dist[i] = LONG_LONG_INFINITY;
    dist[src] = 0;
    for (int it = 0; it < n; it++) {
        bool changed = false;
        for (int i = 0; i < m; i++) {
            long long du = dist[es[i].u];
            if (du == LONG_LONG_INFINITY) continue;
            if (du + es[i].weight < dist[es[i].v]) { dist[es[i].v] = du + es[i].weight; changed = true; }
        }
        if (!changed) return false;
    }
    /* still relaxing after n rounds: spread -INF from vertices on/after negative cycles */
    bool neg = false;
    for (int it = 0; it < n; it++) {
        bool changed = false;
        for (int i = 0; i < m; i++) {
            long long du = dist[es[i].u];
            if (du == LONG_LONG_INFINITY || dist[es[i].v] == -LONG_LONG_INFINITY) continue;
            if (du == -LONG_LONG_INFINITY || du + es[i].weight < dist[es[i].v]) { dist[es[i].v] = -LONG_LONG_INFINITY; changed = neg = true; }
        }
        if (!changed) break;
    }
    return neg;
}

/* topological sort (Kahn, directed graph): order has length n.
 * Returns how many vertices were ordered; < n means there is a cycle. */
static inline int topological_sort(const Graph *g, int *order) {
    int *indeg = (int *)calloc((size_t)g->n + 1, sizeof(int));
    for (int k = 0; k < g->start[g->n]; k++) indeg[g->to[k]]++;
    int head = 0, tail = 0;
    for (int i = 0; i < g->n; i++) if (indeg[i] == 0) order[tail++] = i;
    while (head < tail) {
        int v = order[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++)
            if (--indeg[g->to[k]] == 0) order[tail++] = g->to[k];
    }
    free(indeg);
    return tail;
}

/* Tree: parent / depth from root; order is the BFS order.
 * Walking order backwards goes leaves -> root: tree DP without recursion. */
static inline void tree_bfs(const Graph *g, int root, int *parent, int *depth, int *order) {
    for (int i = 0; i < g->n; i++) parent[i] = -2;
    int head = 0, tail = 0;
    parent[root] = -1; depth[root] = 0; order[tail++] = root;
    while (head < tail) {
        int v = order[head++];
        for (int k = g->start[v]; k < g->start[v + 1]; k++) {
            int to = g->to[k];
            if (parent[to] != -2) continue;
            parent[to] = v; depth[to] = depth[v] + 1; order[tail++] = to;
        }
    }
}

/* direction vectors for grid problems */
CP_UNUSED static const int DELTA_X4[4] = {1, 0, -1, 0};
CP_UNUSED static const int DELTA_Y4[4] = {0, 1, 0, -1};
CP_UNUSED static const int DELTA_X8[8] = {1, 1, 0, -1, -1, -1, 0, 1};
CP_UNUSED static const int DELTA_Y8[8] = {0, 1, 1, 1, 0, -1, -1, -1};

#endif /* CP_GRAPH_H */
