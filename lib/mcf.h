/* ============================================================
 * mcf.h — minimum-cost flow (successive shortest paths with potentials)
 *
 *   MinCostFlow f; mcf_init(&f, n);
 *   int id = mcf_add_edge(&f, u, v, cap, cost);   // directed edge u -> v
 *   ll cost;
 *   ll flow = mcf_flow(&f, s, t, limit, &cost);   // send up to `limit` units as cheaply as possible
 *     flow < limit  =>  only `flow` units could be sent (cost is for those units)
 *     limit = INF_LL => min-cost MAX flow
 *   mcf_edge_flow(&f, id);                        // flow on that edge afterwards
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
#ifndef CP_MCF_H
#define CP_MCF_H
#include "base.h"
#include "heap.h"

typedef struct {
    int n, m, cap_e;
    int *head, *nxt, *to;   /* edge i and i ^ 1 are a forward / reverse pair */
    ll *cap, *cost;
    ll *h, *dist;           /* potentials, Dijkstra distances (reduced costs) */
    int *pe;                /* edge used to reach each vertex */
    bool pot_ready;
} MinCostFlow;

static inline void mcf_init(MinCostFlow *f, int n) {
    f->n = n; f->m = 0; f->cap_e = 16; f->pot_ready = false;
    f->head = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    for (int i = 0; i < n; i++) f->head[i] = -1;
    f->nxt = (int *)malloc(sizeof(int) * (size_t)f->cap_e);
    f->to = (int *)malloc(sizeof(int) * (size_t)f->cap_e);
    f->cap = (ll *)malloc(sizeof(ll) * (size_t)f->cap_e);
    f->cost = (ll *)malloc(sizeof(ll) * (size_t)f->cap_e);
    f->h = (ll *)calloc((size_t)n + 1, sizeof(ll));
    f->dist = (ll *)malloc(sizeof(ll) * (size_t)(n + 1));
    f->pe = (int *)malloc(sizeof(int) * (size_t)(n + 1));
}
static inline void mcf_push_(MinCostFlow *f, int u, int v, ll c, ll w) {
    if (f->m == f->cap_e) {
        f->cap_e *= 2;
        f->nxt = (int *)realloc(f->nxt, sizeof(int) * (size_t)f->cap_e);
        f->to = (int *)realloc(f->to, sizeof(int) * (size_t)f->cap_e);
        f->cap = (ll *)realloc(f->cap, sizeof(ll) * (size_t)f->cap_e);
        f->cost = (ll *)realloc(f->cost, sizeof(ll) * (size_t)f->cap_e);
    }
    f->to[f->m] = v; f->cap[f->m] = c; f->cost[f->m] = w;
    f->nxt[f->m] = f->head[u]; f->head[u] = f->m++;
}
static inline int mcf_add_edge(MinCostFlow *f, int u, int v, ll cap, ll cost) {
    int id = f->m;
    mcf_push_(f, u, v, cap, cost);
    mcf_push_(f, v, u, 0, -cost);
    return id;
}
/* Bellman-Ford from s over edges with capacity: valid potentials even with negative costs */
static inline void mcf_init_potential_(MinCostFlow *f, int s) {
    bool neg = false;
    for (int e = 0; e < f->m; e += 2) if (f->cost[e] < 0 && f->cap[e] > 0) neg = true;
    for (int i = 0; i < f->n; i++) f->h[i] = 0;
    f->pot_ready = true;
    if (!neg) return;   /* all costs >= 0: zero potentials are already valid */
    ll *d = f->dist;
    for (int i = 0; i < f->n; i++) d[i] = INF_LL;
    d[s] = 0;
    for (int it = 0; it < f->n; it++) {
        bool changed = false;
        for (int v = 0; v < f->n; v++) {
            if (d[v] == INF_LL) continue;
            for (int e = f->head[v]; e != -1; e = f->nxt[e])
                if (f->cap[e] > 0 && d[v] + f->cost[e] < d[f->to[e]]) { d[f->to[e]] = d[v] + f->cost[e]; changed = true; }
        }
        if (!changed) break;
    }
    for (int i = 0; i < f->n; i++) f->h[i] = d[i] == INF_LL ? 0 : d[i];
}
static inline bool mcf_dijkstra_(MinCostFlow *f, int s, int t) {
    for (int i = 0; i < f->n; i++) { f->dist[i] = INF_LL; f->pe[i] = -1; }
    HeapDV q = {NULL, 0, 0};
    f->dist[s] = 0;
    HeapDV_push(&q, make_dv(0, s));
    while (q.n) {
        DV cur = HeapDV_pop(&q);
        int v = cur.v;
        if (cur.d != f->dist[v]) continue;
        for (int e = f->head[v]; e != -1; e = f->nxt[e]) {
            if (f->cap[e] <= 0) continue;
            int to = f->to[e];
            ll nd = cur.d + f->cost[e] + f->h[v] - f->h[to];   /* reduced cost >= 0 */
            if (nd < f->dist[to]) { f->dist[to] = nd; f->pe[to] = e; HeapDV_push(&q, make_dv(nd, to)); }
        }
    }
    HeapDV_free(&q);
    return f->dist[t] < INF_LL;
}
static inline ll mcf_flow(MinCostFlow *f, int s, int t, ll limit, ll *cost_out) {
    if (!f->pot_ready) mcf_init_potential_(f, s);
    ll flow = 0, cost = 0;
    while (flow < limit && mcf_dijkstra_(f, s, t)) {
        for (int v = 0; v < f->n; v++) if (f->dist[v] < INF_LL) f->h[v] += f->dist[v];
        ll d = limit - flow;
        for (int v = t; v != s; v = f->to[f->pe[v] ^ 1]) d = min_ll(d, f->cap[f->pe[v]]);
        for (int v = t; v != s; v = f->to[f->pe[v] ^ 1]) { f->cap[f->pe[v]] -= d; f->cap[f->pe[v] ^ 1] += d; }
        flow += d;
        cost += d * (f->h[t] - f->h[s]);
    }
    if (cost_out) *cost_out = cost;
    return flow;
}
static inline ll mcf_edge_flow(const MinCostFlow *f, int id) { return f->cap[id ^ 1]; }
static inline void mcf_free(MinCostFlow *f) {
    free(f->head); free(f->nxt); free(f->to); free(f->cap); free(f->cost);
    free(f->h); free(f->dist); free(f->pe);
}

#endif /* CP_MCF_H */
