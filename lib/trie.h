/* ============================================================
 * trie.h — prefix tree for strings, and binary trie for xor queries
 *
 * String trie (lowercase 'a'..'z' by default; change TRIE_ALPHABET_SIZE / TRIE_FIRST_CHAR
 * before the include for other alphabets):
 *   Trie t; trie_init(&t);
 *   trie_insert(&t, s, len);          // returns the node of the whole word
 *   trie_count_word(&t, s, len);      // how many times s was inserted
 *   trie_count_prefix(&t, s, len);    // how many inserted words start with s
 *   trie_erase(&t, s, len);           // remove one copy (s must be present)
 *   Node 0 is the root; t.nx[v][c] is the child (0 = none), t.pass[v], t.end[v].
 *
 * Memory: Trie uses (TRIE_ALPHABET_SIZE + 2) ints per node = 112 bytes for 26 letters,
 * so 1e6 inserted characters can take ~110 MB. CompactTrie below stores only the
 * children that exist (4 ints = 16 bytes per node) and accepts ANY char, at
 * the cost of scanning a node's children: use it for big alphabets or tight
 * memory limits. Same API with the ctrie_ prefix:
 *   CompactTrie t; compact_trie_init(&t);  compact_trie_insert / compact_trie_count_word / compact_trie_count_prefix / compact_trie_erase
 *
 * Binary trie over non-negative integers < 2^XOR_TRIE_BITS:
 *   XorTrie x; xor_trie_init(&x);
 *   xor_trie_insert(&x, v);  xor_trie_erase(&x, v);  x.cnt[0] (multiset size)
 *   xor_trie_max_xor(&x, v); xor_trie_min_xor(&x, v);   // max / min of (v ^ y) over stored y (set must be non-empty)
 *   xor_trie_count_less(&x, v);                   // how many stored y < v
 *   xor_trie_kth_smallest(&x, k);                          // k-th smallest stored value (0-indexed)
 * ============================================================ */
#ifndef CP_TRIE_H
#define CP_TRIE_H
#include "base.h"

#ifndef TRIE_ALPHABET_SIZE
#define TRIE_ALPHABET_SIZE 26
#endif
#ifndef TRIE_FIRST_CHAR
#define TRIE_FIRST_CHAR 'a'
#endif

typedef struct { int (*nx)[TRIE_ALPHABET_SIZE]; int *pass, *end; int size, cap; } Trie;

static inline int trie_new_node_(Trie *t) {
    if (t->size == t->cap) {
        t->cap *= 2;
        t->nx = (int (*)[TRIE_ALPHABET_SIZE])realloc(t->nx, sizeof(*t->nx) * (size_t)t->cap);
        t->pass = (int *)realloc(t->pass, sizeof(int) * (size_t)t->cap);
        t->end = (int *)realloc(t->end, sizeof(int) * (size_t)t->cap);
    }
    int v = t->size++;
    memset(t->nx[v], 0, sizeof(t->nx[v]));
    t->pass[v] = t->end[v] = 0;
    return v;
}
static inline void trie_init(Trie *t) {
    t->size = 0; t->cap = 16;
    t->nx = (int (*)[TRIE_ALPHABET_SIZE])malloc(sizeof(*t->nx) * (size_t)t->cap);
    t->pass = (int *)malloc(sizeof(int) * (size_t)t->cap);
    t->end = (int *)malloc(sizeof(int) * (size_t)t->cap);
    trie_new_node_(t);   /* root = 0 */
}
static inline int trie_insert(Trie *t, const char *s, int len) {
    int v = 0;
    t->pass[0]++;
    for (int i = 0; i < len; i++) {
        int c = s[i] - TRIE_FIRST_CHAR;
        if (!t->nx[v][c]) { int u = trie_new_node_(t); t->nx[v][c] = u; }
        v = t->nx[v][c];
        t->pass[v]++;
    }
    t->end[v]++;
    return v;
}
/* node of s, or -1 if s is not a prefix of anything inserted */
static inline int trie_find(const Trie *t, const char *s, int len) {
    int v = 0;
    for (int i = 0; i < len; i++) {
        v = t->nx[v][s[i] - TRIE_FIRST_CHAR];
        if (!v) return -1;
    }
    return v;
}
static inline int trie_count_word(const Trie *t, const char *s, int len) { int v = trie_find(t, s, len); return v < 0 ? 0 : t->end[v]; }
static inline int trie_count_prefix(const Trie *t, const char *s, int len) { int v = trie_find(t, s, len); return v < 0 ? 0 : t->pass[v]; }
static inline void trie_erase(Trie *t, const char *s, int len) {
    int v = 0;
    t->pass[0]--;
    for (int i = 0; i < len; i++) { v = t->nx[v][s[i] - TRIE_FIRST_CHAR]; t->pass[v]--; }
    t->end[v]--;
}
static inline void trie_free(Trie *t) { free(t->nx); free(t->pass); free(t->end); }

/* ---------- compact trie: first-child / next-sibling lists ---------- */
typedef struct { int *child, *sib, *pass, *end; unsigned char *ch; int size, cap; } CompactTrie;

static inline int compact_trie_new_node_(CompactTrie *t, unsigned char c) {
    if (t->size == t->cap) {
        t->cap *= 2;
        t->child = (int *)realloc(t->child, sizeof(int) * (size_t)t->cap);
        t->sib = (int *)realloc(t->sib, sizeof(int) * (size_t)t->cap);
        t->pass = (int *)realloc(t->pass, sizeof(int) * (size_t)t->cap);
        t->end = (int *)realloc(t->end, sizeof(int) * (size_t)t->cap);
        t->ch = (unsigned char *)realloc(t->ch, (size_t)t->cap);
    }
    int v = t->size++;
    t->child[v] = t->sib[v] = 0; t->pass[v] = t->end[v] = 0; t->ch[v] = c;
    return v;
}
static inline void compact_trie_init(CompactTrie *t) {
    t->size = 0; t->cap = 16;
    t->child = (int *)malloc(sizeof(int) * 16); t->sib = (int *)malloc(sizeof(int) * 16);
    t->pass = (int *)malloc(sizeof(int) * 16); t->end = (int *)malloc(sizeof(int) * 16);
    t->ch = (unsigned char *)malloc(16);
    compact_trie_new_node_(t, 0);   /* root = 0 */
}
static inline int compact_trie_next_(const CompactTrie *t, int v, unsigned char c) {   /* 0 if missing */
    for (int u = t->child[v]; u; u = t->sib[u]) if (t->ch[u] == c) return u;
    return 0;
}
static inline int compact_trie_insert(CompactTrie *t, const char *s, int len) {
    int v = 0;
    t->pass[0]++;
    for (int i = 0; i < len; i++) {
        unsigned char c = (unsigned char)s[i];
        int u = compact_trie_next_(t, v, c);
        if (!u) { u = compact_trie_new_node_(t, c); t->sib[u] = t->child[v]; t->child[v] = u; }
        v = u;
        t->pass[v]++;
    }
    t->end[v]++;
    return v;
}
static inline int compact_trie_find(const CompactTrie *t, const char *s, int len) {
    int v = 0;
    for (int i = 0; i < len; i++) { v = compact_trie_next_(t, v, (unsigned char)s[i]); if (!v) return -1; }
    return v;
}
static inline int compact_trie_count_word(const CompactTrie *t, const char *s, int len) { int v = compact_trie_find(t, s, len); return v < 0 ? 0 : t->end[v]; }
static inline int compact_trie_count_prefix(const CompactTrie *t, const char *s, int len) { int v = compact_trie_find(t, s, len); return v < 0 ? 0 : t->pass[v]; }
static inline void compact_trie_erase(CompactTrie *t, const char *s, int len) {   /* s must be present */
    int v = 0;
    t->pass[0]--;
    for (int i = 0; i < len; i++) { v = compact_trie_next_(t, v, (unsigned char)s[i]); t->pass[v]--; }
    t->end[v]--;
}
static inline void compact_trie_free(CompactTrie *t) { free(t->child); free(t->sib); free(t->pass); free(t->end); free(t->ch); }

/* ---------- binary trie ---------- */
#ifndef XOR_TRIE_BITS
#define XOR_TRIE_BITS 30           /* values in [0, 2^30); use 60 for 64-bit values */
#endif
typedef struct { int (*ch)[2]; int *cnt; int size, cap; } XorTrie;

static inline int xor_trie_new_node_(XorTrie *x) {
    if (x->size == x->cap) {
        x->cap *= 2;
        x->ch = (int (*)[2])realloc(x->ch, sizeof(*x->ch) * (size_t)x->cap);
        x->cnt = (int *)realloc(x->cnt, sizeof(int) * (size_t)x->cap);
    }
    int v = x->size++;
    x->ch[v][0] = x->ch[v][1] = 0; x->cnt[v] = 0;
    return v;
}
static inline void xor_trie_init(XorTrie *x) {
    x->size = 0; x->cap = 16;
    x->ch = (int (*)[2])malloc(sizeof(*x->ch) * (size_t)x->cap);
    x->cnt = (int *)malloc(sizeof(int) * (size_t)x->cap);
    xor_trie_new_node_(x);
}
static inline void xor_trie_insert(XorTrie *x, long long v) {
    int u = 0;
    x->cnt[0]++;
    for (int b = XOR_TRIE_BITS - 1; b >= 0; b--) {
        int c = (int)((v >> b) & 1);
        if (!x->ch[u][c]) { int w = xor_trie_new_node_(x); x->ch[u][c] = w; }
        u = x->ch[u][c];
        x->cnt[u]++;
    }
}
static inline void xor_trie_erase(XorTrie *x, long long v) {   /* v must be present */
    int u = 0;
    x->cnt[0]--;
    for (int b = XOR_TRIE_BITS - 1; b >= 0; b--) { u = x->ch[u][(v >> b) & 1]; x->cnt[u]--; }
}
/* walk preferring bit (want ^ v-bit); prefer_diff = 1 gives max xor, 0 gives min xor */
static inline long long xor_trie_walk_(const XorTrie *x, long long v, int prefer_diff) {
    int u = 0; long long res = 0;
    for (int b = XOR_TRIE_BITS - 1; b >= 0; b--) {
        int c = (int)((v >> b) & 1), want = c ^ prefer_diff;
        int nx = x->ch[u][want];
        if (nx && x->cnt[nx] > 0) { u = nx; if (want != c) res |= 1LL << b; }
        else { u = x->ch[u][want ^ 1]; if ((want ^ 1) != c) res |= 1LL << b; }
    }
    return res;
}
static inline long long xor_trie_max_xor(const XorTrie *x, long long v) { return xor_trie_walk_(x, v, 1); }
static inline long long xor_trie_min_xor(const XorTrie *x, long long v) { return xor_trie_walk_(x, v, 0); }
static inline int xor_trie_count_less(const XorTrie *x, long long v) {
    int u = 0, res = 0;
    for (int b = XOR_TRIE_BITS - 1; b >= 0 && u >= 0; b--) {
        int c = (int)((v >> b) & 1);
        if (c && x->ch[u][0]) res += x->cnt[x->ch[u][0]];
        u = x->ch[u][c] ? x->ch[u][c] : -1;
    }
    return res;
}
static inline long long xor_trie_kth_smallest(const XorTrie *x, int k) {   /* 0 <= k < x->cnt[0] */
    int u = 0; long long res = 0;
    for (int b = XOR_TRIE_BITS - 1; b >= 0; b--) {
        int l = x->ch[u][0], lc = l ? x->cnt[l] : 0;
        if (k < lc) u = l;
        else { k -= lc; u = x->ch[u][1]; res |= 1LL << b; }
    }
    return res;
}
static inline void xor_trie_free(XorTrie *x) { free(x->ch); free(x->cnt); }

#endif /* CP_TRIE_H */
