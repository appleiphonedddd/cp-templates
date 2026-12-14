/* ============================================================
 * maxflow.h — maximum flow (Dinic) and minimum cut
 *
 *   MaxFlow f; mf_init(&f, n);
 *   int id = mf_add_edge(&f, u, v, cap);   // directed edge u -> v
 *   ll flow = mf_flow(&f, s, t);
 *   mf_edge_flow(&f, id);                  // flow on that edge afterwards
 *   mf_min_cut(&f, s, side);               // side[v] = 1 if v is on the s side of a min cut
 *
 * Undirected edge with capacity c: add u -> v with c and v -> u with c.
 * Complexity O(V^2 E) in general; very fast in practice, O(E sqrt V) on
 * unit-capacity graphs (e.g. bipartite matching).
 * Recursion depth of the DFS is at most the BFS level of t (<= V).
 * ============================================================ */
#ifndef CP_MAXFLOW_H
#define CP_MAXFLOW_H
#include "base.h"

typedef struct {
    int n, m, cap_e;
    int *head, *nxt, *to;   /* edge i and i ^ 1 are a forward / reverse pair */
    ll *cap;
    int *level, *it, *q;
} MaxFlow;

static inline void mf_init(MaxFlow *f, int n) {
    f->n = n; f->m = 0; f->cap_e = 16;
    f->head = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    for (int i = 0; i < n; i++) f->head[i] = -1;
    f->nxt = (int *)malloc(sizeof(int) * (size_t)f->cap_e);
    f->to = (int *)malloc(sizeof(int) * (size_t)f->cap_e);
    f->cap = (ll *)malloc(sizeof(ll) * (size_t)f->cap_e);
    f->level = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    f->it = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    f->q = (int *)malloc(sizeof(int) * (size_t)(n + 1));
}
static inline void mf_push_(MaxFlow *f, int u, int v, ll c) {
    if (f->m == f->cap_e) {
        f->cap_e *= 2;
        f->nxt = (int *)realloc(f->nxt, sizeof(int) * (size_t)f->cap_e);
        f->to = (int *)realloc(f->to, sizeof(int) * (size_t)f->cap_e);
        f->cap = (ll *)realloc(f->cap, sizeof(ll) * (size_t)f->cap_e);
    }
    f->to[f->m] = v; f->cap[f->m] = c; f->nxt[f->m] = f->head[u]; f->head[u] = f->m++;
}
static inline int mf_add_edge(MaxFlow *f, int u, int v, ll c) {
    int id = f->m;
    mf_push_(f, u, v, c);
    mf_push_(f, v, u, 0);
    return id;
}
static inline bool mf_bfs_(MaxFlow *f, int s, int t) {
    for (int i = 0; i < f->n; i++) f->level[i] = -1;
    int head = 0, tail = 0;
    f->level[s] = 0; f->q[tail++] = s;
    while (head < tail) {
        int v = f->q[head++];
        for (int e = f->head[v]; e != -1; e = f->nxt[e])
            if (f->cap[e] > 0 && f->level[f->to[e]] < 0) { f->level[f->to[e]] = f->level[v] + 1; f->q[tail++] = f->to[e]; }
    }
    return f->level[t] >= 0;
}
static ll mf_dfs_(MaxFlow *f, int v, int t, ll up) {
    if (v == t) return up;
    ll res = 0;
    for (; f->it[v] != -1; f->it[v] = f->nxt[f->it[v]]) {
        int e = f->it[v], to = f->to[e];
        if (f->cap[e] <= 0 || f->level[to] != f->level[v] + 1) continue;
        ll d = mf_dfs_(f, to, t, min_ll(up - res, f->cap[e]));
        if (d <= 0) continue;
        f->cap[e] -= d; f->cap[e ^ 1] += d; res += d;
        if (res == up) return res;   /* keep it[v] here: this edge may still have capacity */
    }
    f->level[v] = -1;   /* dead end for this phase */
    return res;
}
static inline ll mf_flow(MaxFlow *f, int s, int t) {
    ll flow = 0;
    while (mf_bfs_(f, s, t)) {
        for (int i = 0; i < f->n; i++) f->it[i] = f->head[i];
        ll d;
        while ((d = mf_dfs_(f, s, t, INF_LL)) > 0) flow += d;
    }
    return flow;
}
static inline ll mf_edge_flow(const MaxFlow *f, int id) { return f->cap[id ^ 1]; }
/* after mf_flow: side[v] = 1 if v is reachable from s in the residual graph */
static inline void mf_min_cut(MaxFlow *f, int s, char *side) {
    for (int i = 0; i < f->n; i++) side[i] = 0;
    int head = 0, tail = 0;
    side[s] = 1; f->q[tail++] = s;
    while (head < tail) {
        int v = f->q[head++];
        for (int e = f->head[v]; e != -1; e = f->nxt[e])
            if (f->cap[e] > 0 && !side[f->to[e]]) { side[f->to[e]] = 1; f->q[tail++] = f->to[e]; }
    }
}
static inline void mf_free(MaxFlow *f) { free(f->head); free(f->nxt); free(f->to); free(f->cap); free(f->level); free(f->it); free(f->q); }

#endif /* CP_MAXFLOW_H */
