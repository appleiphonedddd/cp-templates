/* ============================================================
 * aho_corasick.h — multi-pattern matching (Aho-Corasick automaton)
 *
 *   AhoCorasick ac; ac_init(&ac);
 *   int id = ac_add(&ac, pat, len);       // pattern ids 0, 1, 2, ... (duplicates allowed)
 *   ac_build(&ac);                        // call once, after all patterns
 *
 *   ll total = ac_count_total(&ac, text, n);   // total occurrences of all patterns
 *   ac_count_each(&ac, text, n, cnt);          // cnt[id] = occurrences of pattern id
 *
 * Automaton for DP ("count strings of length L avoiding / containing patterns"):
 *   states 0 .. ac.size-1, start = 0, next state = ac.go[v][c - AC_BASE]
 *   ac.match[v] = number of patterns ending at state v (0 = "safe" state)
 *
 * Alphabet: lowercase 'a'..'z' by default; #define AC_SIGMA / AC_BASE before
 * the include for others (e.g. AC_SIGMA 2, AC_BASE '0' for binary strings).
 *
 * Complexity: build O(total pattern length * AC_SIGMA), each text O(n).
 * Memory: AC_SIGMA + 4 ints per state (~120 bytes with 26 letters).
 * ============================================================ */
#ifndef CP_AHO_CORASICK_H
#define CP_AHO_CORASICK_H
#include "base.h"

#ifndef AC_SIGMA
#define AC_SIGMA 26
#endif
#ifndef AC_BASE
#define AC_BASE 'a'
#endif

typedef struct {
    int (*go)[AC_SIGMA];   /* full transition table after ac_build */
    int *fail;             /* suffix link */
    int *end_cnt;          /* patterns ending exactly at this state */
    ll *match;             /* patterns ending at this state or any suffix-link ancestor */
    int *order;            /* BFS order of states (built by ac_build) */
    int *pat_node;         /* state of each pattern */
    int size, cap, npat, pat_cap;
} AhoCorasick;

static inline int ac_new_node_(AhoCorasick *ac) {
    if (ac->size == ac->cap) {
        ac->cap *= 2;
        ac->go = (int (*)[AC_SIGMA])realloc(ac->go, sizeof(*ac->go) * (size_t)ac->cap);
        ac->end_cnt = (int *)realloc(ac->end_cnt, sizeof(int) * (size_t)ac->cap);
    }
    int v = ac->size++;
    for (int c = 0; c < AC_SIGMA; c++) ac->go[v][c] = -1;
    ac->end_cnt[v] = 0;
    return v;
}
static inline void ac_init(AhoCorasick *ac) {
    ac->size = 0; ac->cap = 16; ac->npat = 0; ac->pat_cap = 16;
    ac->go = (int (*)[AC_SIGMA])malloc(sizeof(*ac->go) * 16);
    ac->end_cnt = (int *)malloc(sizeof(int) * 16);
    ac->pat_node = (int *)malloc(sizeof(int) * 16);
    ac->fail = ac->order = NULL; ac->match = NULL;
    ac_new_node_(ac);   /* root = 0 */
}
static inline int ac_add(AhoCorasick *ac, const char *s, int len) {
    int v = 0;
    for (int i = 0; i < len; i++) {
        int c = s[i] - AC_BASE;
        if (ac->go[v][c] == -1) { int u = ac_new_node_(ac); ac->go[v][c] = u; }
        v = ac->go[v][c];
    }
    ac->end_cnt[v]++;
    if (ac->npat == ac->pat_cap) { ac->pat_cap *= 2; ac->pat_node = (int *)realloc(ac->pat_node, sizeof(int) * (size_t)ac->pat_cap); }
    ac->pat_node[ac->npat] = v;
    return ac->npat++;
}
static inline void ac_build(AhoCorasick *ac) {
    int n = ac->size;
    ac->fail = (int *)malloc(sizeof(int) * (size_t)n);
    ac->order = (int *)malloc(sizeof(int) * (size_t)n);
    ac->match = (ll *)malloc(sizeof(ll) * (size_t)n);
    int head = 0, tail = 0;
    ac->fail[0] = 0; ac->match[0] = ac->end_cnt[0];
    ac->order[tail++] = 0;
    while (head < tail) {
        int v = ac->order[head++];
        for (int c = 0; c < AC_SIGMA; c++) {
            int u = ac->go[v][c];
            if (u != -1) {
                ac->fail[u] = (v == 0) ? 0 : ac->go[ac->fail[v]][c];
                ac->match[u] = ac->end_cnt[u] + ac->match[ac->fail[u]];   /* fail[u] is shallower: already done */
                ac->order[tail++] = u;
            } else {
                ac->go[v][c] = (v == 0) ? 0 : ac->go[ac->fail[v]][c];
            }
        }
    }
}
static inline ll ac_count_total(const AhoCorasick *ac, const char *text, int n) {
    ll res = 0;
    for (int i = 0, v = 0; i < n; i++) { v = ac->go[v][text[i] - AC_BASE]; res += ac->match[v]; }
    return res;
}
static inline void ac_count_each(const AhoCorasick *ac, const char *text, int n, ll *cnt) {
    ll *hit = (ll *)calloc((size_t)ac->size, sizeof(ll));
    for (int i = 0, v = 0; i < n; i++) { v = ac->go[v][text[i] - AC_BASE]; hit[v]++; }
    for (int i = ac->size - 1; i > 0; i--) { int v = ac->order[i]; hit[ac->fail[v]] += hit[v]; }   /* deepest first */
    for (int k = 0; k < ac->npat; k++) cnt[k] = hit[ac->pat_node[k]];
    free(hit);
}
static inline void ac_free(AhoCorasick *ac) {
    free(ac->go); free(ac->end_cnt); free(ac->pat_node); free(ac->fail); free(ac->order); free(ac->match);
}

#endif /* CP_AHO_CORASICK_H */
