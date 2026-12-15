/* ============================================================
 * aho_corasick.h — multi-pattern matching (Aho-Corasick automaton)
 *
 *   AhoCorasick ac; aho_corasick_init(&ac);
 *   int id = aho_corasick_add(&ac, pat, len);       // pattern ids 0, 1, 2, ... (duplicates allowed)
 *   aho_corasick_build(&ac);                        // call once, after all patterns
 *
 *   long long total = aho_corasick_count_total(&ac, text, n);   // total occurrences of all patterns
 *   aho_corasick_count_each(&ac, text, n, cnt);          // cnt[id] = occurrences of pattern id
 *
 * Automaton for DP ("count strings of length L avoiding / containing patterns"):
 *   states 0 .. ac.size-1, start = 0, next state = ac.go[v][c - AHO_CORASICK_FIRST_CHAR]
 *   ac.match[v] = number of patterns ending at state v (0 = "safe" state)
 *
 * Alphabet: lowercase 'a'..'z' by default; #define AHO_CORASICK_ALPHABET_SIZE / AHO_CORASICK_FIRST_CHAR before
 * the include for others (e.g. AHO_CORASICK_ALPHABET_SIZE 2, AHO_CORASICK_FIRST_CHAR '0' for binary strings).
 *
 * Complexity: build O(total pattern length * AHO_CORASICK_ALPHABET_SIZE), each text O(n).
 * Memory: AHO_CORASICK_ALPHABET_SIZE + 4 ints per state (~120 bytes with 26 letters).
 * ============================================================ */
#ifndef CP_AHO_CORASICK_H
#define CP_AHO_CORASICK_H
#include "base.h"

#ifndef AHO_CORASICK_ALPHABET_SIZE
#define AHO_CORASICK_ALPHABET_SIZE 26
#endif
#ifndef AHO_CORASICK_FIRST_CHAR
#define AHO_CORASICK_FIRST_CHAR 'a'
#endif

typedef struct {
    int (*go)[AHO_CORASICK_ALPHABET_SIZE];   /* full transition table after aho_corasick_build */
    int *fail;             /* suffix link */
    int *end_count;          /* patterns ending exactly at this state */
    long long *match;             /* patterns ending at this state or any suffix-link ancestor */
    int *order;            /* BFS order of states (built by aho_corasick_build) */
    int *pattern_node;         /* state of each pattern */
    int size, cap, pattern_count, pattern_capacity;
} AhoCorasick;

static inline int aho_corasick_new_node_(AhoCorasick *ac) {
    if (ac->size == ac->cap) {
        ac->cap *= 2;
        ac->go = (int (*)[AHO_CORASICK_ALPHABET_SIZE])realloc(ac->go, sizeof(*ac->go) * (size_t)ac->cap);
        ac->end_count = (int *)realloc(ac->end_count, sizeof(int) * (size_t)ac->cap);
    }
    int v = ac->size++;
    for (int c = 0; c < AHO_CORASICK_ALPHABET_SIZE; c++) ac->go[v][c] = -1;
    ac->end_count[v] = 0;
    return v;
}
static inline void aho_corasick_init(AhoCorasick *ac) {
    ac->size = 0; ac->cap = 16; ac->pattern_count = 0; ac->pattern_capacity = 16;
    ac->go = (int (*)[AHO_CORASICK_ALPHABET_SIZE])malloc(sizeof(*ac->go) * 16);
    ac->end_count = (int *)malloc(sizeof(int) * 16);
    ac->pattern_node = (int *)malloc(sizeof(int) * 16);
    ac->fail = ac->order = NULL; ac->match = NULL;
    aho_corasick_new_node_(ac);   /* root = 0 */
}
static inline int aho_corasick_add(AhoCorasick *ac, const char *s, int len) {
    int v = 0;
    for (int i = 0; i < len; i++) {
        int c = s[i] - AHO_CORASICK_FIRST_CHAR;
        if (ac->go[v][c] == -1) { int u = aho_corasick_new_node_(ac); ac->go[v][c] = u; }
        v = ac->go[v][c];
    }
    ac->end_count[v]++;
    if (ac->pattern_count == ac->pattern_capacity) { ac->pattern_capacity *= 2; ac->pattern_node = (int *)realloc(ac->pattern_node, sizeof(int) * (size_t)ac->pattern_capacity); }
    ac->pattern_node[ac->pattern_count] = v;
    return ac->pattern_count++;
}
static inline void aho_corasick_build(AhoCorasick *ac) {
    int n = ac->size;
    ac->fail = (int *)malloc(sizeof(int) * (size_t)n);
    ac->order = (int *)malloc(sizeof(int) * (size_t)n);
    ac->match = (long long *)malloc(sizeof(long long) * (size_t)n);
    int head = 0, tail = 0;
    ac->fail[0] = 0; ac->match[0] = ac->end_count[0];
    ac->order[tail++] = 0;
    while (head < tail) {
        int v = ac->order[head++];
        for (int c = 0; c < AHO_CORASICK_ALPHABET_SIZE; c++) {
            int u = ac->go[v][c];
            if (u != -1) {
                ac->fail[u] = (v == 0) ? 0 : ac->go[ac->fail[v]][c];
                ac->match[u] = ac->end_count[u] + ac->match[ac->fail[u]];   /* fail[u] is shallower: already done */
                ac->order[tail++] = u;
            } else {
                ac->go[v][c] = (v == 0) ? 0 : ac->go[ac->fail[v]][c];
            }
        }
    }
}
static inline long long aho_corasick_count_total(const AhoCorasick *ac, const char *text, int n) {
    long long res = 0;
    for (int i = 0, v = 0; i < n; i++) { v = ac->go[v][text[i] - AHO_CORASICK_FIRST_CHAR]; res += ac->match[v]; }
    return res;
}
static inline void aho_corasick_count_each(const AhoCorasick *ac, const char *text, int n, long long *cnt) {
    long long *hit = (long long *)calloc((size_t)ac->size, sizeof(long long));
    for (int i = 0, v = 0; i < n; i++) { v = ac->go[v][text[i] - AHO_CORASICK_FIRST_CHAR]; hit[v]++; }
    for (int i = ac->size - 1; i > 0; i--) { int v = ac->order[i]; hit[ac->fail[v]] += hit[v]; }   /* deepest first */
    for (int k = 0; k < ac->pattern_count; k++) cnt[k] = hit[ac->pattern_node[k]];
    free(hit);
}
static inline void aho_corasick_free(AhoCorasick *ac) {
    free(ac->go); free(ac->end_count); free(ac->pattern_node); free(ac->fail); free(ac->order); free(ac->match);
}

#endif /* CP_AHO_CORASICK_H */
