/* ============================================================
 * min_cost_flow.h — minimum-cost flow (successive shortest paths with potentials)
 *
 *   MinCostFlow f; min_cost_flow_init(&f, n);
 *   int id = min_cost_flow_add_edge(&f, u, v, cap, cost);   // directed edge u -> v
 *   long long cost;
 *   long long flow = min_cost_flow_solve(&f, s, t, limit, &cost);   // send up to `limit` units as cheaply as possible
 *     flow < limit  =>  only `flow` units could be sent (cost is for those units)
 *     limit = LONG_LONG_INFINITY => min-cost MAX flow
 *   min_cost_flow_edge_flow(&f, id);                        // flow on that edge afterwards
 *
 * Costs may be negative as long as the graph has NO negative cycle
 * (initial potentials come from one Bellman-Ford pass).
 * Undirected edge with capacity c and cost w: add u -> v and v -> u, both (c, w).
 *
 * Complexity: O(F * (E log V)) where F = number of augmentations (at most the
 * flow value; usually far fewer). Each augmentation is one Dijkstra.
 *
 * Typical uses: assignment problems (n workers, n jobs, cost matrix),
 * "pick k disjoint paths with minimum total length", transport problems.
 * For a maximum-WEIGHT problem, negate the weights.
 * ============================================================ */
#ifndef CP_MIN_COST_FLOW_H
#define CP_MIN_COST_FLOW_H
#include "base.h"
#include "heap.h"

typedef struct {
    int n, m, cap_e;
    int *head, *nxt, *to;   /* edge i and i ^ 1 are a forward / reverse pair */
    long long *cap, *cost;
    long long *h, *dist;           /* potentials, Dijkstra distances (reduced costs) */
    int *pe;                /* edge used to reach each vertex */
    bool pot_ready;
} MinCostFlow;

static inline void min_cost_flow_init(MinCostFlow *f, int n) {
    f->n = n; f->m = 0; f->cap_e = 16; f->pot_ready = false;
    f->head = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    for (int i = 0; i < n; i++) f->head[i] = -1;
    f->nxt = (int *)malloc(sizeof(int) * (size_t)f->cap_e);
    f->to = (int *)malloc(sizeof(int) * (size_t)f->cap_e);
    f->cap = (long long *)malloc(sizeof(long long) * (size_t)f->cap_e);
    f->cost = (long long *)malloc(sizeof(long long) * (size_t)f->cap_e);
    f->h = (long long *)calloc((size_t)n + 1, sizeof(long long));
    f->dist = (long long *)malloc(sizeof(long long) * (size_t)(n + 1));
    f->pe = (int *)malloc(sizeof(int) * (size_t)(n + 1));
}
static inline void min_cost_flow_push_(MinCostFlow *f, int u, int v, long long c, long long w) {
    if (f->m == f->cap_e) {
        f->cap_e *= 2;
        f->nxt = (int *)realloc(f->nxt, sizeof(int) * (size_t)f->cap_e);
        f->to = (int *)realloc(f->to, sizeof(int) * (size_t)f->cap_e);
        f->cap = (long long *)realloc(f->cap, sizeof(long long) * (size_t)f->cap_e);
        f->cost = (long long *)realloc(f->cost, sizeof(long long) * (size_t)f->cap_e);
    }
    f->to[f->m] = v; f->cap[f->m] = c; f->cost[f->m] = w;
    f->nxt[f->m] = f->head[u]; f->head[u] = f->m++;
}
static inline int min_cost_flow_add_edge(MinCostFlow *f, int u, int v, long long cap, long long cost) {
    int id = f->m;
    min_cost_flow_push_(f, u, v, cap, cost);
    min_cost_flow_push_(f, v, u, 0, -cost);
    return id;
}
/* Bellman-Ford from s over edges with capacity: valid potentials even with negative costs */
static inline void min_cost_flow_init_potential_(MinCostFlow *f, int s) {
    bool neg = false;
    for (int e = 0; e < f->m; e += 2) if (f->cost[e] < 0 && f->cap[e] > 0) neg = true;
    for (int i = 0; i < f->n; i++) f->h[i] = 0;
    f->pot_ready = true;
    if (!neg) return;   /* all costs >= 0: zero potentials are already valid */
    long long *d = f->dist;
    for (int i = 0; i < f->n; i++) d[i] = LONG_LONG_INFINITY;
    d[s] = 0;
    for (int it = 0; it < f->n; it++) {
        bool changed = false;
        for (int v = 0; v < f->n; v++) {
            if (d[v] == LONG_LONG_INFINITY) continue;
            for (int e = f->head[v]; e != -1; e = f->nxt[e])
                if (f->cap[e] > 0 && d[v] + f->cost[e] < d[f->to[e]]) { d[f->to[e]] = d[v] + f->cost[e]; changed = true; }
        }
        if (!changed) break;
    }
    for (int i = 0; i < f->n; i++) f->h[i] = d[i] == LONG_LONG_INFINITY ? 0 : d[i];
}
static inline bool min_cost_flow_dijkstra_(MinCostFlow *f, int s, int t) {
    for (int i = 0; i < f->n; i++) { f->dist[i] = LONG_LONG_INFINITY; f->pe[i] = -1; }
    HeapDistanceVertex q = {NULL, 0, 0};
    f->dist[s] = 0;
    HeapDistanceVertex_push(&q, make_distance_vertex(0, s));
    while (q.n) {
        DistanceVertex cur = HeapDistanceVertex_pop(&q);
        int v = cur.vertex;
        if (cur.distance != f->dist[v]) continue;
        for (int e = f->head[v]; e != -1; e = f->nxt[e]) {
            if (f->cap[e] <= 0) continue;
            int to = f->to[e];
            long long nd = cur.distance + f->cost[e] + f->h[v] - f->h[to];   /* reduced cost >= 0 */
            if (nd < f->dist[to]) { f->dist[to] = nd; f->pe[to] = e; HeapDistanceVertex_push(&q, make_distance_vertex(nd, to)); }
        }
    }
    HeapDistanceVertex_free(&q);
    return f->dist[t] < LONG_LONG_INFINITY;
}
static inline long long min_cost_flow_solve(MinCostFlow *f, int s, int t, long long limit, long long *cost_out) {
    if (!f->pot_ready) min_cost_flow_init_potential_(f, s);
    long long flow = 0, cost = 0;
    while (flow < limit && min_cost_flow_dijkstra_(f, s, t)) {
        for (int v = 0; v < f->n; v++) if (f->dist[v] < LONG_LONG_INFINITY) f->h[v] += f->dist[v];
        long long d = limit - flow;
        for (int v = t; v != s; v = f->to[f->pe[v] ^ 1]) d = minimum(d, f->cap[f->pe[v]]);
        for (int v = t; v != s; v = f->to[f->pe[v] ^ 1]) { f->cap[f->pe[v]] -= d; f->cap[f->pe[v] ^ 1] += d; }
        flow += d;
        cost += d * (f->h[t] - f->h[s]);
    }
    if (cost_out) *cost_out = cost;
    return flow;
}
static inline long long min_cost_flow_edge_flow(const MinCostFlow *f, int id) { return f->cap[id ^ 1]; }
static inline void min_cost_flow_free(MinCostFlow *f) {
    free(f->head); free(f->nxt); free(f->to); free(f->cap); free(f->cost);
    free(f->h); free(f->dist); free(f->pe);
}

#endif /* CP_MIN_COST_FLOW_H */
