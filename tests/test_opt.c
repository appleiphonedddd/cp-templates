/* Stress tests for the optimized / memory-saving additions:
 * NTT (Montgomery), SA-IS, matrix, inline search macros, Mo macro,
 * HLD, compact trie, hash map at 75% load, int sparse tables, arena.
 *   gcc -std=c11 -O2 -Wall -Wextra -fsanitize=address,undefined tests/test_opt.c -o t3 -lm && ./t3
 */
#define HASHMAP_MAX_LOAD_PERCENT 75
#include "../lib/base.h"
#include "../lib/sort.h"
#include "../lib/hashmap.h"
#include "../lib/segment_tree.h"
#include "../lib/sparse_table.h"
#include "../lib/mo_algorithm.h"
#include "../lib/graph.h"
#include "../lib/tree.h"
#include "../lib/lca.h"
#include "../lib/hld.h"
#include "../lib/matrix.h"
#include "../lib/convolution.h"
#include "../lib/trie.h"
#include "../lib/suffix_array.h"

static int fails = 0;
#define CHECK(cond, ...) do { if (!(cond)) { fails++; fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); if (fails > 20) exit(1); } } while (0)

/* ---------------- NTT ---------------- */
static inline long long mod_norm_t_(long long x, long long m) { x %= m; return x < 0 ? x + m : x; }
static void test_ntt(void) {
    for (int it = 0; it < 400; it++) {
        int na = (int)random_range(1, it < 200 ? 200 : 1500), nb = (int)random_range(1, it < 200 ? 200 : 1500);
        long long *a = NEW_ARRAY(long long, na), *b = NEW_ARRAY(long long, nb), *c = NEW_ARRAY(long long, 2 * (na + nb)), *d = NEW_ARRAY(long long, 2 * (na + nb));
        long long mods[4] = {998244353LL, 167772161LL, 469762049LL, 754974721LL}, gs[4] = {3, 3, 3, 11};
        int mi = it % 4; long long mod = mods[mi];
        for (int i = 0; i < na; i++) a[i] = it % 5 == 0 ? random_range(-1000000000000LL, 1000000000000LL) : random_range(0, mod - 1);
        for (int i = 0; i < nb; i++) b[i] = random_range(0, mod - 1);
        if (it % 7 == 0) for (int i = 0; i < na; i++) a[i] = mod - 1;    /* extreme values */
        bool sq = it % 6 == 0;
        convolution_mod(a, na, sq ? a : b, sq ? na : nb, c, mod, gs[mi]);
        int mb = sq ? na : nb; const long long *bb = sq ? a : b;
        for (int i = 0; i < na + mb - 1; i++) d[i] = 0;
        for (int i = 0; i < na; i++) { long long x = mod_norm_t_(a[i], mod); for (int j = 0; j < mb; j++) d[i + j] = (d[i + j] + x * mod_norm_t_(bb[j], mod)) % mod; }
        CHECK(memcmp(c, d, sizeof(long long) * (size_t)(na + mb - 1)) == 0, "ntt mod=%lld na=%d nb=%d sq=%d", mod, na, mb, sq);
        free(a); free(b); free(c); free(d);
    }
}

/* ---------------- SA-IS ---------------- */
static int *g_s; static int g_n;
static int cmp_sfx_int(const void *x, const void *y) {
    int i = *(const int *)x, j = *(const int *)y;
    while (i < g_n && j < g_n && g_s[i] == g_s[j]) { i++; j++; }
    if (i == g_n) return j == g_n ? 0 : -1;
    if (j == g_n) return 1;
    return g_s[i] < g_s[j] ? -1 : 1;
}
static void test_sais(void) {
    for (int it = 0; it < 1500; it++) {
        int n = (int)random_range(0, it < 1000 ? 200 : 3000), m = (int)random_range(1, it % 3 == 0 ? 2 : (it % 3 == 1 ? 26 : 3000));
        int *s = NEW_ARRAY(int, n), *sa = NEW_ARRAY(int, n), *ref = NEW_ARRAY(int, n);
        int kind = it % 5;
        for (int i = 0; i < n; i++) {
            if (kind == 0) s[i] = (int)random_range(0, m - 1);
            else if (kind == 1) s[i] = 0;                                 /* all equal */
            else if (kind == 2) s[i] = (i % 3) % m;                       /* periodic */
            else if (kind == 3) s[i] = (int)((n - i) % m);                /* decreasing runs */
            else s[i] = (int)((long long)i * i % 7 % m);
        }
        suffix_array_int(s, n, m, sa);
        sa_doubling_(s, n, m, ref);
        CHECK(n == 0 || memcmp(sa, ref, sizeof(int) * (size_t)n) == 0, "sa-is vs doubling n=%d m=%d kind=%d", n, m, kind);
        if (n <= 400) {
            for (int i = 0; i < n; i++) ref[i] = i;
            g_s = s; g_n = n;
            qsort(ref, (size_t)n, sizeof(int), cmp_sfx_int);
            CHECK(n == 0 || memcmp(sa, ref, sizeof(int) * (size_t)n) == 0, "sa-is vs brute");
        }
        free(s); free(sa); free(ref);
    }
}

/* ---------------- matrix ---------------- */
static void test_matrix(void) {
    for (int it = 0; it < 60; it++) {
        int k = (int)random_range(1, 45); long long e = random_range(0, 12);
        Matrix A = matrix_new(k);
        for (int i = 0; i < k * k; i++) A.a[i] = it % 4 == 0 ? MOD - 1 : random_range(0, MOD - 1);
        Matrix P = matrix_power(&A, e), R = matrix_identity(k);
        for (int s = 0; s < e; s++) {   /* naive: % after every multiply */
            Matrix T = matrix_new(k);
            for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) { long long acc = 0; for (int x = 0; x < k; x++) acc = (acc + MATRIX_AT(R, i, x) * MATRIX_AT(A, x, j)) % MOD; MATRIX_AT(T, i, j) = acc; }
            matrix_free(&R); R = T;
        }
        CHECK(memcmp(P.a, R.a, sizeof(long long) * (size_t)(k * k)) == 0, "matrix_power k=%d e=%lld", k, e);
        long long v[45], o1[45], o2[45];
        for (int i = 0; i < k; i++) v[i] = random_range(0, MOD - 1);
        matrix_power_vector(&A, e, v, o1);
        matrix_multiply_vector(&P, v, o2);
        CHECK(memcmp(o1, o2, sizeof(long long) * (size_t)k) == 0, "matrix_power_vector");
        matrix_free(&A); matrix_free(&P); matrix_free(&R);
    }
}

/* ---------------- inline search / binary search / Mo ---------------- */
static inline long long op_sum(long long a, long long b) { return a + b; }
static inline long long e_sum(void) { return 0; }
DEFINE_SEGMENT_TREE(SumSeg, long long, op_sum, e_sum)
static long long g_lim;
static inline bool le_lim(long long s) { return s <= g_lim; }
DEFINE_SEGMENT_TREE_SEARCH(SumSeg, long long, op_sum, e_sum, le_lim)
static bool le_lim_ptr(long long s) { return s <= g_lim; }
static long long bs_t;
static bool bs_ok(long long x) { return x * x <= bs_t; }
static bool bs_ok2(long long x) { return x * x >= bs_t; }

static void test_macros(void) {
    for (int it = 0; it < 300; it++) {
        int n = (int)random_range(0, 80);
        long long a[80]; for (int i = 0; i < n; i++) a[i] = random_range(0, 10);
        SumSeg t; SumSeg_init(&t, n, a);
        for (int q = 0; q < 100; q++) {
            g_lim = random_range(0, 150);
            int l = (int)random_range(0, n), r = (int)random_range(0, n);
            CHECK(SumSeg_max_right_le_lim(&t, l) == SumSeg_max_right(&t, l, le_lim_ptr), "max_right macro");
            CHECK(SumSeg_min_left_le_lim(&t, r) == SumSeg_min_left(&t, r, le_lim_ptr), "min_left macro");
        }
        SumSeg_free(&t);
    }
    for (int it = 0; it < 3000; it++) {
        bs_t = random_range(0, 1000000000000LL);
        long long lo = random_range(-5, 3), hi = random_range(0, 2000000), r1, r2;
        long long local_t = bs_t;   /* the macro may use local variables */
        BINARY_SEARCH_LAST_TRUE(r1, lo, hi, x, x * x <= local_t);
        CHECK(r1 == binary_search_last_true(lo, hi, bs_ok), "BINARY_SEARCH_LAST_TRUE");
        BINARY_SEARCH_FIRST_TRUE(r2, lo, hi, x, x * x >= local_t);
        CHECK(r2 == binary_search_first_true(lo, hi, bs_ok2), "BINARY_SEARCH_FIRST_TRUE");
    }
    for (int it = 0; it < 60; it++) {
        int n = (int)random_range(1, 1500), q = (int)random_range(1, 2000), V = (int)random_range(1, 40);
        int *a = NEW_ARRAY(int, n), *L = NEW_ARRAY(int, q), *R = NEW_ARRAY(int, q), *order = NEW_ARRAY(int, q), *ans = NEW_ARRAY(int, q), *cnt = NEW_ARRAY(int, V);
        for (int i = 0; i < n; i++) a[i] = (int)random_range(0, V - 1);
        for (int i = 0; i < q; i++) { L[i] = (int)random_range(0, n); R[i] = (int)random_range(0, n); if (L[i] > R[i]) { int tt = L[i]; L[i] = R[i]; R[i] = tt; } }
        mo_order(n, L, R, q, order);
        int cur = 0;
        MO_LOOP(order, q, L, R, qi, p,
                { if (cnt[a[p]]++ == 0) cur++; },
                { if (--cnt[a[p]] == 0) cur--; },
                { ans[qi] = cur; });
        for (int i = 0; i < q; i += 5) {
            char seen[40] = {0}; int d = 0;
            for (int j = L[i]; j < R[i]; j++) if (!seen[a[j]]) { seen[a[j]] = 1; d++; }
            CHECK(ans[i] == d, "MO_LOOP");
        }
        free(a); free(L); free(R); free(order); free(ans); free(cnt);
    }
}

/* ---------------- HLD ---------------- */
static void test_hld(void) {
    for (int it = 0; it < 400; it++) {
        int n = (int)random_range(1, 80);
        Edge es[80];
        for (int i = 1; i < n; i++) {
            int p = it % 3 == 0 ? i - 1 : (int)random_range(it % 3 == 1 ? 0 : (i > 5 ? i - 5 : 0), i - 1);   /* path, random, bushy */
            es[i - 1] = make_edge(p, i, random_range(0, 9));
            if (random_64bit() & 1) { int t = es[i - 1].u; es[i - 1].u = es[i - 1].v; es[i - 1].v = t; }
        }
        Graph g; graph_build(&g, n, es, n - 1, false);
        int root = (int)random_range(0, n - 1);
        LCA L; lca_init(&L, &g, root);       /* already validated against brute force in test_more.c */
        HLD h; hld_init(&h, &g, root);
        bool perm[80] = {false}; bool ok = true;
        for (int v = 0; v < n; v++) { if (h.position[v] < 0 || h.position[v] >= n || perm[h.position[v]]) ok = false; else perm[h.position[v]] = true; if (h.vertex_at[h.position[v]] != v) ok = false; }
        CHECK(ok, "hld pos is a permutation");
        int sz[80]; subtree_sizes(&L, sz);
        for (int v = 0; v < n; v++) {
            CHECK(h.size[v] == sz[v] && h.parent[v] == L.parent[v] && h.depth[v] == L.depth[v], "hld size/parent/depth");
            for (int w = 0; w < n; w++) {   /* w in subtree(v) <=> pos in range */
                bool in = lca(&L, v, w) == v;
                CHECK(in == (h.position[w] >= h.position[v] && h.position[w] < h.position[v] + h.size[v]), "hld subtree range");
            }
            if (h.heavy[v] != -1) CHECK(h.position[h.heavy[v]] == h.position[v] + 1 && h.head[h.heavy[v]] == h.head[v], "heavy chain contiguous");
        }
        for (int q = 0; q < 60; q++) {
            int u = (int)random_range(0, n - 1), v = (int)random_range(0, n - 1), k = (int)random_range(0, 90);
            CHECK(hld_lca(&h, u, v) == lca(&L, u, v), "hld_lca");
            CHECK(hld_distance(&h, u, v) == lca_distance(&L, u, v) && hld_weighted_distance(&h, u, v) == lca_weighted_distance(&L, u, v), "hld_distance");
            CHECK(hld_kth_ancestor(&h, u, k) == kth_ancestor(&L, u, k), "hld_kth_ancestor");
            CHECK(hld_path_kth_vertex(&h, u, v, k) == path_kth_vertex(&L, u, v, k), "hld_path_kth_vertex");
            for (int em = 0; em < 2; em++) {
                int ls[64], rs[64], cnt = hld_path(&h, u, v, ls, rs, em);
                char mark[80] = {0}; bool good = true; int total = 0;
                for (int i = 0; i < cnt; i++) for (int x = ls[i]; x < rs[i]; x++) { if (mark[h.vertex_at[x]]) good = false; mark[h.vertex_at[x]] = 1; total++; }
                int w = lca(&L, u, v), expect = lca_distance(&L, u, v) + (em ? 0 : 1);
                for (int x = 0; x < n; x++) {
                    bool onpath = (lca(&L, x, u) == x || lca(&L, x, v) == x) && lca(&L, x, w) == w;
                    if (em && x == w) onpath = false;
                    if ((bool)mark[x] != onpath) good = false;
                }
                CHECK(good && total == expect, "hld_path em=%d", em);
            }
        }
        lca_free(&L); hld_free(&h); graph_free(&g);
    }
    int n = 300000; Edge *es = NEW_ARRAY(Edge, n);
    for (int i = 1; i < n; i++) es[i - 1] = make_edge(i - 1, i, 1);
    Graph g; graph_build(&g, n, es, n - 1, false);
    HLD h; hld_init(&h, &g, 0);
    CHECK(hld_lca(&h, n - 1, 7) == 7 && hld_kth_ancestor(&h, n - 1, n - 1) == 0, "hld long path");
    hld_free(&h); graph_free(&g); free(es);
}

/* ---------------- tries / hashmap / sparse int / arena ---------------- */
static void test_memory(void) {
    for (int it = 0; it < 200; it++) {
        Trie t; trie_init(&t); CompactTrie c; compact_trie_init(&c);
        char words[80][8]; int wlen[80], cnt = 0, alive[80];
        for (int q = 0; q < 300; q++) {
            int op = (int)random_range(0, 3);
            char s[8]; int len = (int)random_range(0, 6);
            for (int i = 0; i < len; i++) s[i] = (char)('a' + random_range(0, 3));
            if (op == 0 && cnt < 80) { trie_insert(&t, s, len); compact_trie_insert(&c, s, len); memcpy(words[cnt], s, 8); wlen[cnt] = len; alive[cnt++] = 1; }
            else if (op == 1 && cnt) { int i = (int)random_range(0, cnt - 1); if (alive[i]) { trie_erase(&t, words[i], wlen[i]); compact_trie_erase(&c, words[i], wlen[i]); alive[i] = 0; } }
            else CHECK(trie_count_word(&t, s, len) == compact_trie_count_word(&c, s, len) && trie_count_prefix(&t, s, len) == compact_trie_count_prefix(&c, s, len), "ctrie");
        }
        trie_free(&t); compact_trie_free(&c);
    }
    CompactTrie c; compact_trie_init(&c);   /* arbitrary bytes, including > 127 */
    char w1[3] = {(char)200, 'Z', '0'}, w2[2] = {(char)200, '!'};
    compact_trie_insert(&c, w1, 3); compact_trie_insert(&c, w2, 2); compact_trie_insert(&c, w2, 2);
    CHECK(compact_trie_count_prefix(&c, w1, 1) == 3 && compact_trie_count_word(&c, w2, 2) == 2 && compact_trie_count_word(&c, w1, 2) == 0, "ctrie bytes");
    compact_trie_free(&c);

    for (int it = 0; it < 30; it++) {
        HashMap m; hashmap_init(&m, (int)random_range(0, 20));
        long long ref[300]; bool has[300] = {false};
        for (int q = 0; q < 6000; q++) {
            int i = (int)random_range(0, 299); long long k = (long long)i * 1000003LL - 7;
            int t = (int)random_range(0, 3);
            if (t == 0) { *hashmap_at(&m, k) += 3; if (!has[i]) { has[i] = true; ref[i] = 0; } ref[i] += 3; }
            else if (t == 1) { CHECK(hashmap_erase(&m, k) == has[i], "hm75 erase"); has[i] = false; }
            else { long long *p = hashmap_find(&m, k); CHECK((p != NULL) == has[i] && (!p || *p == ref[i]), "hm75 find"); }
            CHECK(m.size * 100 <= m.cap * HASHMAP_MAX_LOAD_PERCENT, "hm75 load");
        }
        hashmap_free(&m);
    }

    for (int it = 0; it < 200; it++) {
        int n = (int)random_range(1, 120); int a[120];
        for (int i = 0; i < n; i++) a[i] = (int)random_range(INT_MIN / 2, INT_MAX / 2);
        SparseTableMinInt mn; SparseTableMinInt_init(&mn, a, n); SparseTableMaxInt mx; SparseTableMaxInt_init(&mx, a, n);
        for (int q = 0; q < 50; q++) {
            int l = (int)random_range(0, n - 1), r = (int)random_range(l + 1, n), lo = INT_MAX, hi = INT_MIN;
            for (int i = l; i < r; i++) { if (a[i] < lo) lo = a[i]; if (a[i] > hi) hi = a[i]; }
            CHECK(SparseTableMinInt_query(&mn, l, r) == lo && SparseTableMaxInt_query(&mx, l, r) == hi, "sparse int");
        }
        SparseTableMinInt_free(&mn); SparseTableMaxInt_free(&mx);
    }

    /* arena: zero-filled, aligned, no overlap, reuse after reset, big blocks */
    size_t peak = 0;
    for (int round = 0; round < 200; round++) {
        int k = (int)random_range(1, 40); long long *ptr[40]; int len[40]; size_t req = 0;
        for (int i = 0; i < k; i++) {
            len[i] = (int)random_range(0, round % 10 == 0 ? 400000 : 3000);
            req += ((size_t)(len[i] + 1) * sizeof(long long) + 15) & ~(size_t)15;
            ptr[i] = PER_TEST_ARRAY(long long, len[i]);
            bool z = ((uintptr_t)ptr[i] & 15) == 0;
            for (int j = 0; j <= len[i]; j++) if (ptr[i][j] != 0) z = false;
            CHECK(z, "arena zero/aligned");
            for (int j = 0; j <= len[i]; j++) ptr[i][j] = i;
        }
        for (int i = 0; i < k; i++) { bool ok = true; for (int j = 0; j <= len[i]; j++) if (ptr[i][j] != i) ok = false; CHECK(ok, "arena overlap"); }
        if (req > peak) peak = req;
        arena_reset();
    }
    size_t chunks = 0, bytes = 0;
    for (CpArenaChunk_ *c2 = cp_arena_head_; c2; c2 = c2->next) { chunks++; bytes += c2->cap; }
    CHECK(chunks == 1 && bytes <= 2 * peak + ((size_t)2 << 20), "arena bounded by 2x peak (%zu bytes, peak %zu)", bytes, peak);
    /* a test-case loop that would leak ~8 GB with NEW_ARRAY/calloc and no free */
    for (int t = 0; t < 10000; t++) { long long *a = PER_TEST_ARRAY(long long, 100000); a[99999] = t; arena_reset(); }
    size_t bytes2 = 0;
    for (CpArenaChunk_ *c2 = cp_arena_head_; c2; c2 = c2->next) bytes2 += c2->cap;
    CHECK(bytes2 == bytes, "arena did not grow during 10000 test cases");
    fprintf(stderr, "  (largest test case %.1f MB -> arena %.1f MB; unchanged after 10000 more test cases)\n",
            (double)peak / (1 << 20), (double)bytes2 / (1 << 20));
}

int main(void) {
    test_ntt();     fprintf(stderr, "ntt ok\n");
    test_sais();    fprintf(stderr, "sa-is ok\n");
    test_matrix();  fprintf(stderr, "matrix ok\n");
    test_macros();  fprintf(stderr, "inline search / bsearch / mo macros ok\n");
    test_hld();     fprintf(stderr, "hld ok\n");
    test_memory();  fprintf(stderr, "ctrie / hashmap 75%% / sparse int / arena ok\n");
    fprintf(stderr, fails ? "\n%d FAILURES\n" : "\nALL PASSED\n", fails);
    return fails != 0;
}
