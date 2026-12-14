/* ============================================================
 * scc.h — strongly connected components (iterative Tarjan) and 2-SAT
 *
 *   Graph g; graph_build(&g, n, es, m, true);   // directed
 *   int *comp = ALLOC(int, n);
 *   int k = scc(&g, comp);
 *     comp[v] in [0, k); components are numbered in TOPOLOGICAL order:
 *     for every edge u -> v, comp[u] <= comp[v].
 *   Condensation DAG: for every edge (u, v) with comp[u] != comp[v],
 *     add edge comp[u] -> comp[v] (dedupe if needed).
 *
 * 2-SAT:
 *   TwoSat ts; ts_init(&ts, n);                 // variables x_0 .. x_{n-1}
 *   ts_add_clause(&ts, i, true, j, false);      // (x_i == true) OR (x_j == false)
 *   ts_implies / ts_set / ts_not_both helpers below
 *   if (ts_solve(&ts)) ts.ans[i] is a valid assignment
 * ============================================================ */
#ifndef CP_SCC_H
#define CP_SCC_H
#include "base.h"
#include "graph.h"

static inline int scc(const Graph *g, int *comp) {
    int n = g->n;
    int *idx = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int *low = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int *it = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int *st = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    int *cs = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    char *on = (char *)calloc((size_t)n + 1, 1);
    for (int i = 0; i < n; i++) idx[i] = -1;
    int timer = 0, top = 0, k = 0;
    for (int s = 0; s < n; s++) {
        if (idx[s] != -1) continue;
        int csz = 0;
        idx[s] = low[s] = timer++; st[top++] = s; on[s] = 1; cs[csz++] = s; it[s] = g->start[s];
        while (csz) {
            int v = cs[csz - 1];
            if (it[v] < g->start[v + 1]) {
                int to = g->to[it[v]++];
                if (idx[to] == -1) {
                    idx[to] = low[to] = timer++; st[top++] = to; on[to] = 1;
                    cs[csz++] = to; it[to] = g->start[to];
                } else if (on[to] && idx[to] < low[v]) low[v] = idx[to];
            } else {
                csz--;
                if (csz) { int p = cs[csz - 1]; if (low[v] < low[p]) low[p] = low[v]; }
                if (low[v] == idx[v]) {
                    int w;
                    do { w = st[--top]; on[w] = 0; comp[w] = k; } while (w != v);
                    k++;
                }
            }
        }
    }
    for (int i = 0; i < n; i++) comp[i] = k - 1 - comp[i];   /* Tarjan emits reverse topological order */
    free(idx); free(low); free(it); free(st); free(cs); free(on);
    return k;
}

/* ---------- 2-SAT ---------- literal of x_i being true is 2i, false is 2i+1 */
typedef struct { int n, m, cap; Edge *es; bool *ans; } TwoSat;

static inline void ts_init(TwoSat *t, int n) {
    t->n = n; t->m = 0; t->cap = 16;
    t->es = (Edge *)malloc(sizeof(Edge) * (size_t)t->cap);
    t->ans = (bool *)calloc((size_t)n + 1, sizeof(bool));
}
static inline void ts_edge_(TwoSat *t, int a, int b) {
    if (t->m == t->cap) { t->cap *= 2; t->es = (Edge *)realloc(t->es, sizeof(Edge) * (size_t)t->cap); }
    t->es[t->m++] = make_edge(a, b, 0);
}
/* (x_i == f) OR (x_j == g) */
static inline void ts_add_clause(TwoSat *t, int i, bool f, int j, bool g) {
    int a = 2 * i + (f ? 0 : 1), b = 2 * j + (g ? 0 : 1);
    ts_edge_(t, a ^ 1, b);   /* not a -> b */
    ts_edge_(t, b ^ 1, a);   /* not b -> a */
}
static inline void ts_implies(TwoSat *t, int i, bool f, int j, bool g) { ts_add_clause(t, i, !f, j, g); }  /* (x_i==f) -> (x_j==g) */
static inline void ts_set(TwoSat *t, int i, bool f) { ts_add_clause(t, i, f, i, f); }                      /* force x_i == f */
static inline void ts_not_both(TwoSat *t, int i, bool f, int j, bool g) { ts_add_clause(t, i, !f, j, !g); } /* not (x_i==f and x_j==g) */
static inline bool ts_solve(TwoSat *t) {
    Graph g; graph_build(&g, 2 * t->n, t->es, t->m, true);
    int *comp = (int *)malloc(sizeof(int) * (size_t)(2 * t->n + 1));
    scc(&g, comp);
    bool ok = true;
    for (int i = 0; i < t->n; i++) {
        if (comp[2 * i] == comp[2 * i + 1]) { ok = false; break; }
        t->ans[i] = comp[2 * i] > comp[2 * i + 1];   /* the literal later in topo order is true */
    }
    free(comp); graph_free(&g);
    return ok;
}
static inline void ts_free(TwoSat *t) { free(t->es); free(t->ans); }

#endif /* CP_SCC_H */
