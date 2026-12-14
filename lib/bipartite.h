/* ============================================================
 * bipartite.h — maximum bipartite matching (Hopcroft-Karp), O(E sqrt V)
 *
 *   BiMatch b; bm_init(&b, nl, nr);   // left vertices 0..nl-1, right 0..nr-1
 *   bm_add_edge(&b, l, r);
 *   int k = bm_solve(&b);             // size of a maximum matching
 *   b.match_l[l] = matched right vertex or -1;  b.match_r[r] likewise
 *
 * Related facts (König): in a bipartite graph,
 *   minimum vertex cover = maximum matching,
 *   maximum independent set = V - maximum matching.
 * ============================================================ */
#ifndef CP_BIPARTITE_H
#define CP_BIPARTITE_H
#include "base.h"

typedef struct {
    int nl, nr, m, cap;
    int *eu, *ev;                  /* raw edge list */
    int *start, *adj;              /* CSR built in bm_solve */
    int *match_l, *match_r, *dist, *it, *q;
} BiMatch;

static inline void bm_init(BiMatch *b, int nl, int nr) {
    b->nl = nl; b->nr = nr; b->m = 0; b->cap = 16;
    b->eu = (int *)malloc(sizeof(int) * (size_t)b->cap);
    b->ev = (int *)malloc(sizeof(int) * (size_t)b->cap);
    b->start = b->adj = NULL;
    b->match_l = (int *)malloc(sizeof(int) * (size_t)(nl + 1));
    b->match_r = (int *)malloc(sizeof(int) * (size_t)(nr + 1));
    b->dist = (int *)malloc(sizeof(int) * (size_t)(nl + 1));
    b->it = (int *)malloc(sizeof(int) * (size_t)(nl + 1));
    b->q = (int *)malloc(sizeof(int) * (size_t)(nl + 1));
}
static inline void bm_add_edge(BiMatch *b, int l, int r) {
    if (b->m == b->cap) {
        b->cap *= 2;
        b->eu = (int *)realloc(b->eu, sizeof(int) * (size_t)b->cap);
        b->ev = (int *)realloc(b->ev, sizeof(int) * (size_t)b->cap);
    }
    b->eu[b->m] = l; b->ev[b->m] = r; b->m++;
}
static inline bool bm_bfs_(BiMatch *b) {
    int head = 0, tail = 0;
    bool found = false;
    for (int u = 0; u < b->nl; u++) {
        if (b->match_l[u] == -1) { b->dist[u] = 0; b->q[tail++] = u; }
        else b->dist[u] = -1;
    }
    while (head < tail) {
        int u = b->q[head++];
        for (int k = b->start[u]; k < b->start[u + 1]; k++) {
            int w = b->match_r[b->adj[k]];
            if (w == -1) found = true;
            else if (b->dist[w] == -1) { b->dist[w] = b->dist[u] + 1; b->q[tail++] = w; }
        }
    }
    return found;
}
static bool bm_dfs_(BiMatch *b, int u) {
    for (; b->it[u] < b->start[u + 1]; b->it[u]++) {
        int r = b->adj[b->it[u]], w = b->match_r[r];
        if (w == -1 || (b->dist[w] == b->dist[u] + 1 && bm_dfs_(b, w))) {
            b->match_l[u] = r; b->match_r[r] = u;
            b->it[u]++;
            return true;
        }
    }
    b->dist[u] = -1;
    return false;
}
static inline int bm_solve(BiMatch *b) {
    free(b->start); free(b->adj);
    b->start = (int *)calloc((size_t)b->nl + 2, sizeof(int));
    b->adj = (int *)malloc(sizeof(int) * (size_t)(b->m + 1));
    for (int i = 0; i < b->m; i++) b->start[b->eu[i] + 1]++;
    for (int i = 0; i < b->nl; i++) b->start[i + 1] += b->start[i];
    int *pos = (int *)malloc(sizeof(int) * (size_t)(b->nl + 1));
    memcpy(pos, b->start, sizeof(int) * (size_t)(b->nl + 1));
    for (int i = 0; i < b->m; i++) b->adj[pos[b->eu[i]]++] = b->ev[i];
    free(pos);
    for (int i = 0; i < b->nl; i++) b->match_l[i] = -1;
    for (int i = 0; i < b->nr; i++) b->match_r[i] = -1;
    int res = 0;
    while (bm_bfs_(b)) {
        for (int u = 0; u < b->nl; u++) b->it[u] = b->start[u];
        for (int u = 0; u < b->nl; u++) if (b->match_l[u] == -1 && bm_dfs_(b, u)) res++;
    }
    return res;
}
static inline void bm_free(BiMatch *b) {
    free(b->eu); free(b->ev); free(b->start); free(b->adj);
    free(b->match_l); free(b->match_r); free(b->dist); free(b->it); free(b->q);
}

#endif /* CP_BIPARTITE_H */
