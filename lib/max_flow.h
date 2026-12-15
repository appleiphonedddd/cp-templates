/* ============================================================
 * max_flow.h — maximum flow (Dinic) and minimum cut
 *
 *   MaxFlow f; max_flow_init(&f, n);
 *   int id = max_flow_add_edge(&f, u, v, cap);   // directed edge u -> v
 *   long long flow = max_flow_solve(&f, s, t);
 *   max_flow_edge_flow(&f, id);                  // flow on that edge afterwards
 *   max_flow_min_cut(&f, s, side);               // side[v] = 1 if v is on the s side of a min cut
 *
 * Undirected edge with capacity c: add u -> v with c and v -> u with c.
 * Complexity O(V^2 E) in general; very fast in practice, O(E sqrt V) on
 * unit-capacity graphs (e.g. bipartite matching).
 * Recursion depth of the DFS is at most the BFS level of t (<= V).
 * ============================================================ */
#ifndef CP_MAX_FLOW_H
#define CP_MAX_FLOW_H
#include "base.h"

typedef struct {
    int n, m, cap_e;
    int *head, *nxt, *to;   /* edge i and i ^ 1 are a forward / reverse pair */
    long long *cap;
    int *level, *it, *q;
} MaxFlow;

static inline void max_flow_init(MaxFlow *f, int n) {
    f->n = n; f->m = 0; f->cap_e = 16;
    f->head = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    for (int i = 0; i < n; i++) f->head[i] = -1;
    f->nxt = (int *)malloc(sizeof(int) * (size_t)f->cap_e);
    f->to = (int *)malloc(sizeof(int) * (size_t)f->cap_e);
    f->cap = (long long *)malloc(sizeof(long long) * (size_t)f->cap_e);
    f->level = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    f->it = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    f->q = (int *)malloc(sizeof(int) * (size_t)(n + 1));
}
static inline void max_flow_push_(MaxFlow *f, int u, int v, long long c) {
    if (f->m == f->cap_e) {
        f->cap_e *= 2;
        f->nxt = (int *)realloc(f->nxt, sizeof(int) * (size_t)f->cap_e);
        f->to = (int *)realloc(f->to, sizeof(int) * (size_t)f->cap_e);
        f->cap = (long long *)realloc(f->cap, sizeof(long long) * (size_t)f->cap_e);
    }
    f->to[f->m] = v; f->cap[f->m] = c; f->nxt[f->m] = f->head[u]; f->head[u] = f->m++;
}
static inline int max_flow_add_edge(MaxFlow *f, int u, int v, long long c) {
    int id = f->m;
    max_flow_push_(f, u, v, c);
    max_flow_push_(f, v, u, 0);
    return id;
}
static inline bool max_flow_bfs_(MaxFlow *f, int s, int t) {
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
static long long max_flow_dfs_(MaxFlow *f, int v, int t, long long up) {
    if (v == t) return up;
    long long res = 0;
    for (; f->it[v] != -1; f->it[v] = f->nxt[f->it[v]]) {
        int e = f->it[v], to = f->to[e];
        if (f->cap[e] <= 0 || f->level[to] != f->level[v] + 1) continue;
        long long d = max_flow_dfs_(f, to, t, minimum(up - res, f->cap[e]));
        if (d <= 0) continue;
        f->cap[e] -= d; f->cap[e ^ 1] += d; res += d;
        if (res == up) return res;   /* keep it[v] here: this edge may still have capacity */
    }
    f->level[v] = -1;   /* dead end for this phase */
    return res;
}
static inline long long max_flow_solve(MaxFlow *f, int s, int t) {
    long long flow = 0;
    while (max_flow_bfs_(f, s, t)) {
        for (int i = 0; i < f->n; i++) f->it[i] = f->head[i];
        long long d;
        while ((d = max_flow_dfs_(f, s, t, LONG_LONG_INFINITY)) > 0) flow += d;
    }
    return flow;
}
static inline long long max_flow_edge_flow(const MaxFlow *f, int id) { return f->cap[id ^ 1]; }
/* after max_flow_solve: side[v] = 1 if v is reachable from s in the residual graph */
static inline void max_flow_min_cut(MaxFlow *f, int s, char *side) {
    for (int i = 0; i < f->n; i++) side[i] = 0;
    int head = 0, tail = 0;
    side[s] = 1; f->q[tail++] = s;
    while (head < tail) {
        int v = f->q[head++];
        for (int e = f->head[v]; e != -1; e = f->nxt[e])
            if (f->cap[e] > 0 && !side[f->to[e]]) { side[f->to[e]] = 1; f->q[tail++] = f->to[e]; }
    }
}
static inline void max_flow_free(MaxFlow *f) { free(f->head); free(f->nxt); free(f->to); free(f->cap); free(f->level); free(f->it); free(f->q); }

#endif /* CP_MAX_FLOW_H */
