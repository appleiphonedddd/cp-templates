/* Stress tests for the advanced modules: each one against a brute-force solution.
 *   gcc -std=c11 -O2 -Wall -Wextra -fsanitize=address,undefined tests/test_more.c -o t2 -lm && ./t2
 */
#include "../lib/base.h"
#include "../lib/math.h"
#include "../lib/graph.h"
#include "../lib/tree.h"
#include "../lib/lca.h"
#include "../lib/scc.h"
#include "../lib/maxflow.h"
#include "../lib/bipartite.h"
#include "../lib/sparse_table.h"
#include "../lib/matrix.h"
#include "../lib/ntt.h"
#include "../lib/trie.h"
#include "../lib/suffix_array.h"
#include "../lib/str.h"
#include "../lib/geometry.h"
#include "../lib/mo.h"

static int fails = 0;
#define CHECK(cond, ...) do { if (!(cond)) { fails++; fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); if (fails > 20) exit(1); } } while (0)

/* ---------------- tree ---------------- */
static void test_tree(void) {
    for (int it = 0; it < 300; it++) {
        int n = (int)rng_range(1, 60);
        Edge es[64];
        for (int i = 1; i < n; i++) es[i - 1] = make_edge(i, (int)rng_range(0, i - 1), rng_range(0, 9));
        for (int i = 0; i < n - 1; i++) if (rng64() & 1) { int t = es[i].u; es[i].u = es[i].v; es[i].v = t; }
        Graph g; graph_build(&g, n, es, n - 1, false);
        int root = (int)rng_range(0, n - 1);
        LCA L; lca_init(&L, &g, root);
        /* brute: parents from tree_dists, depth by climbing */
        ll wd[64]; int par[64]; tree_dists(&g, root, wd, par);
        int dep[64];
        for (int v = 0; v < n; v++) { dep[v] = 0; for (int x = v; par[x] != -1; x = par[x]) dep[v]++; }
        for (int v = 0; v < n; v++) CHECK(L.parent[v] == par[v] && L.depth[v] == dep[v] && L.wdepth[v] == wd[v], "lca_init");
        for (int q = 0; q < 50; q++) {
            int u = (int)rng_range(0, n - 1), v = (int)rng_range(0, n - 1);
            int a = u, b = v;
            while (dep[a] > dep[b]) a = par[a];
            while (dep[b] > dep[a]) b = par[b];
            while (a != b) { a = par[a]; b = par[b]; }
            CHECK(lca(&L, u, v) == a, "lca");
            CHECK(lca_dist(&L, u, v) == dep[u] + dep[v] - 2 * dep[a], "lca_dist");
            ll du[64]; tree_dists(&g, u, du, NULL);
            CHECK(lca_wdist(&L, u, v) == du[v], "lca_wdist");
            int k = (int)rng_range(0, 70), x = u;
            for (int s = 0; s < k && x != -1; s++) x = par[x];
            CHECK(kth_ancestor(&L, u, k) == (k > dep[u] ? -1 : x), "kth_ancestor");
            /* explicit path u -> a -> v */
            int path[130], len = 0, tmp[64], tl = 0;
            for (int y = u; y != a; y = par[y]) path[len++] = y;
            path[len++] = a;
            for (int y = v; y != a; y = par[y]) tmp[tl++] = y;
            while (tl) path[len++] = tmp[--tl];
            int kk = (int)rng_range(0, len + 2);
            CHECK(path_kth(&L, u, v, kk) == (kk < len ? path[kk] : -1), "path_kth");
        }
        int sz[64]; subtree_sizes(&L, sz);
        for (int v = 0; v < n; v++) { int c = 0; for (int w = 0; w < n; w++) { int x = w; while (x != -1 && x != v) x = par[x]; c += x == v; } CHECK(sz[v] == c, "subtree"); }
        int a, b; ll d = tree_diameter(&g, &a, &b), best = 0;
        for (int u = 0; u < n; u++) { ll du[64]; tree_dists(&g, u, du, NULL); for (int v = 0; v < n; v++) if (du[v] > best) best = du[v]; }
        ll da[64]; tree_dists(&g, a, da, NULL);
        CHECK(d == best && da[b] == d, "diameter");
        lca_free(&L); graph_free(&g);
    }
    /* long path: must not overflow the stack */
    int n = 300000; Edge *es = ALLOC(Edge, n);
    for (int i = 1; i < n; i++) es[i - 1] = make_edge(i - 1, i, 1);
    Graph g; graph_build(&g, n, es, n - 1, false);
    LCA L; lca_init(&L, &g, 0);
    CHECK(lca(&L, n - 1, n / 2) == n / 2 && lca_dist(&L, 5, n - 1) == n - 6 && tree_diameter(&g, NULL, NULL) == n - 1, "long path");
    lca_free(&L); graph_free(&g); free(es);
}

/* ---------------- scc / 2-sat / bellman-ford ---------------- */
static void test_scc(void) {
    for (int it = 0; it < 500; it++) {
        int n = (int)rng_range(1, 12), m = (int)rng_range(0, 30);
        Edge es[32];
        for (int i = 0; i < m; i++) es[i] = make_edge((int)rng_range(0, n - 1), (int)rng_range(0, n - 1), 0);
        Graph g; graph_build(&g, n, es, m, true);
        int comp[16]; int k = scc(&g, comp);
        bool r[16][16]; memset(r, 0, sizeof r);
        for (int i = 0; i < n; i++) r[i][i] = true;
        for (int i = 0; i < m; i++) r[es[i].u][es[i].v] = true;
        for (int c = 0; c < n; c++) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (r[i][c] && r[c][j]) r[i][j] = true;
        int mx = -1;
        for (int i = 0; i < n; i++) { if (comp[i] > mx) mx = comp[i]; for (int j = 0; j < n; j++) CHECK((comp[i] == comp[j]) == (r[i][j] && r[j][i]), "scc same"); }
        CHECK(mx + 1 == k, "scc count");
        for (int i = 0; i < m; i++) CHECK(comp[es[i].u] <= comp[es[i].v], "scc topo");
        graph_free(&g);
    }
    for (int it = 0; it < 500; it++) {
        int n = (int)rng_range(1, 8), m = (int)rng_range(0, 20);
        int ci[24], cj[24]; bool cf[24], cg[24];
        TwoSat ts; ts_init(&ts, n);
        for (int c = 0; c < m; c++) {
            ci[c] = (int)rng_range(0, n - 1); cj[c] = (int)rng_range(0, n - 1); cf[c] = rng64() & 1; cg[c] = rng64() & 1;
            ts_add_clause(&ts, ci[c], cf[c], cj[c], cg[c]);
        }
        bool brute = false;
        for (int mask = 0; mask < (1 << n) && !brute; mask++) {
            bool ok = true;
            for (int c = 0; c < m; c++) if (!((((mask >> ci[c]) & 1) == cf[c]) || (((mask >> cj[c]) & 1) == cg[c]))) { ok = false; break; }
            if (ok) brute = true;
        }
        bool got = ts_solve(&ts);
        CHECK(got == brute, "2sat sat");
        if (got) for (int c = 0; c < m; c++) CHECK(ts.ans[ci[c]] == cf[c] || ts.ans[cj[c]] == cg[c], "2sat assignment");
        ts_free(&ts);
    }
    for (int it = 0; it < 1000; it++) {
        int n = (int)rng_range(1, 8), m = (int)rng_range(0, 16), src = (int)rng_range(0, n - 1);
        Edge es[16];
        for (int i = 0; i < m; i++) es[i] = make_edge((int)rng_range(0, n - 1), (int)rng_range(0, n - 1), rng_range(it % 2 ? -3 : -10, 10));
        ll d[8][8]; bool r[8][8];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { d[i][j] = i == j ? 0 : INF_LL; r[i][j] = i == j; }
        for (int i = 0; i < m; i++) { if (es[i].w < d[es[i].u][es[i].v]) d[es[i].u][es[i].v] = es[i].w; r[es[i].u][es[i].v] = true; }
        for (int c = 0; c < n; c++) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            if (r[i][c] && r[c][j]) r[i][j] = true;
            if (d[i][c] < INF_LL && d[c][j] < INF_LL && d[i][c] + d[c][j] < d[i][j]) d[i][j] = d[i][c] + d[c][j];
        }
        ll dist[8]; bool neg = bellman_ford(n, es, m, src, dist), anyneg = false;
        for (int v = 0; v < n; v++) {
            bool minus = false;
            for (int c = 0; c < n; c++) if (d[c][c] < 0 && r[src][c] && r[c][v]) minus = true;
            if (minus) { anyneg = true; CHECK(dist[v] == -INF_LL, "bf -inf"); }
            else if (!r[src][v]) CHECK(dist[v] == INF_LL, "bf unreachable");
            else CHECK(dist[v] == d[src][v], "bf dist %lld vs %lld", dist[v], d[src][v]);
        }
        CHECK(neg == anyneg, "bf ret");
    }
}

/* ---------------- flow / matching ---------------- */
static void test_flow(void) {
    for (int it = 0; it < 500; it++) {
        int n = (int)rng_range(2, 8), m = (int)rng_range(0, 20), s = 0, t = n - 1;
        int eu[20], ev[20]; ll ec[20], id[20];
        MaxFlow f; mf_init(&f, n);
        for (int i = 0; i < m; i++) {
            eu[i] = (int)rng_range(0, n - 1); ev[i] = (int)rng_range(0, n - 1); ec[i] = rng_range(0, 10);
            id[i] = mf_add_edge(&f, eu[i], ev[i], ec[i]);
        }
        ll flow = mf_flow(&f, s, t), best = INF_LL;
        for (int mask = 0; mask < (1 << n); mask++) {
            if (!(mask & 1) || (mask >> t & 1)) continue;
            ll c = 0; for (int i = 0; i < m; i++) if ((mask >> eu[i] & 1) && !(mask >> ev[i] & 1)) c += ec[i];
            if (c < best) best = c;
        }
        CHECK(flow == best, "maxflow %lld vs %lld", flow, best);
        ll bal[8] = {0};
        for (int i = 0; i < m; i++) {
            ll fl = mf_edge_flow(&f, (int)id[i]);
            CHECK(fl >= 0 && fl <= ec[i], "edge flow range");
            bal[eu[i]] -= fl; bal[ev[i]] += fl;
        }
        for (int v = 1; v < n - 1; v++) CHECK(bal[v] == 0, "conservation");
        CHECK(bal[t] == flow, "flow value");
        char side[8]; mf_min_cut(&f, s, side);
        ll cut = 0; for (int i = 0; i < m; i++) if (side[eu[i]] && !side[ev[i]]) cut += ec[i];
        CHECK(side[s] && !side[t] && cut == flow, "min cut");
        mf_free(&f);
    }
    for (int it = 0; it < 500; it++) {
        int nl = (int)rng_range(0, 7), nr = (int)rng_range(0, 7), m = (nl && nr) ? (int)rng_range(0, 25) : 0;
        int adj[8] = {0};
        BiMatch b; bm_init(&b, nl, nr);
        for (int i = 0; i < m; i++) { int l = (int)rng_range(0, nl - 1), r = (int)rng_range(0, nr - 1); bm_add_edge(&b, l, r); adj[l] |= 1 << r; }
        /* brute: dp over left vertices with used-right mask */
        static int dp[9][128];
        for (int i = nl; i >= 0; i--) for (int mask = 0; mask < (1 << nr); mask++) {
            if (i == nl) { dp[i][mask] = 0; continue; }
            int bst = dp[i + 1][mask];
            for (int r = 0; r < nr; r++) if ((adj[i] >> r & 1) && !(mask >> r & 1) && 1 + dp[i + 1][mask | 1 << r] > bst) bst = 1 + dp[i + 1][mask | 1 << r];
            dp[i][mask] = bst;
        }
        int k = bm_solve(&b), cnt = 0;
        CHECK(k == dp[0][0], "matching size %d vs %d", k, dp[0][0]);
        for (int l = 0; l < nl; l++) if (b.match_l[l] != -1) { cnt++; CHECK((adj[l] >> b.match_l[l] & 1) && b.match_r[b.match_l[l]] == l, "matching valid"); }
        CHECK(cnt == k, "matching count");
        bm_free(&b);
    }
    /* big unit-capacity run */
    int n = 20000; BiMatch b; bm_init(&b, n, n);
    for (int i = 0; i < n; i++) { bm_add_edge(&b, i, i); if (i + 1 < n) bm_add_edge(&b, i, i + 1); }
    CHECK(bm_solve(&b) == n, "big matching");
    bm_free(&b);
}

/* ---------------- sparse table / matrix / ntt ---------------- */
static inline ll gcd_op(ll a, ll b) { return gcd_ll(a, b); }
DEFINE_SPARSE_TABLE(SparseGcd, ll, gcd_op)

static void test_math2(void) {
    for (int it = 0; it < 300; it++) {
        int n = (int)rng_range(1, 100);
        ll a[100]; for (int i = 0; i < n; i++) a[i] = rng_range(-50, 50);
        SparseMin mn; SparseMin_init(&mn, a, n);
        SparseMax mx; SparseMax_init(&mx, a, n);
        SparseGcd sg; SparseGcd_init(&sg, a, n);
        for (int q = 0; q < 100; q++) {
            int l = (int)rng_range(0, n - 1), r = (int)rng_range(l + 1, n);
            ll lo = INF_LL, hi = -INF_LL, gg = 0;
            for (int i = l; i < r; i++) { if (a[i] < lo) lo = a[i]; if (a[i] > hi) hi = a[i]; gg = gcd_ll(gg, a[i]); }
            CHECK(SparseMin_query(&mn, l, r) == lo && SparseMax_query(&mx, l, r) == hi && SparseGcd_query(&sg, l, r) == gg, "sparse");
        }
        SparseMin_free(&mn); SparseMax_free(&mx); SparseGcd_free(&sg);
    }
    for (int it = 0; it < 200; it++) {
        int k = (int)rng_range(1, 5); ll e = rng_range(0, 30);
        Mat A = mat_new(k);
        for (int i = 0; i < k * k; i++) A.a[i] = rng_range(0, MOD - 1);
        Mat P = mat_pow(&A, e), R = mat_identity(k);
        for (int s = 0; s < e; s++) { Mat T = mat_mul(&R, &A); mat_free(&R); R = T; }
        CHECK(memcmp(P.a, R.a, sizeof(ll) * (size_t)(k * k)) == 0, "mat_pow");
        ll v[5], o1[5], o2[5];
        for (int i = 0; i < k; i++) v[i] = rng_range(0, MOD - 1);
        mat_mul_vec(&P, v, o1);
        for (int i = 0; i < k; i++) { o2[i] = 0; for (int j = 0; j < k; j++) o2[i] = (o2[i] + MAT(P, i, j) * v[j]) % MOD; }
        CHECK(memcmp(o1, o2, sizeof(ll) * (size_t)k) == 0, "mat_mul_vec");
        mat_free(&A); mat_free(&P); mat_free(&R);
    }
    Mat F = mat_new(2); MAT(F, 0, 0) = MAT(F, 0, 1) = MAT(F, 1, 0) = 1;
    Mat P = mat_pow(&F, 90);
    CHECK(MAT(P, 0, 1) == 2880067194370816120LL % MOD, "fib(90)");
    mat_free(&F); mat_free(&P);
    for (int it = 0; it < 300; it++) {
        int na = (int)rng_range(1, 300), nb = (int)rng_range(1, 300);
        ll a[300], b[300], c[600], d[600];
        for (int i = 0; i < na; i++) a[i] = it % 3 ? rng_range(0, NTT_MOD - 1) : rng_range(-1000000000000LL, 1000000000000LL);
        for (int i = 0; i < nb; i++) b[i] = rng_range(0, NTT_MOD - 1);
        convolution(a, na, b, nb, c);
        for (int i = 0; i < na + nb - 1; i++) d[i] = 0;
        for (int i = 0; i < na; i++) for (int j = 0; j < nb; j++) d[i + j] = (d[i + j] + mod_norm(a[i], NTT_MOD) * b[j]) % NTT_MOD;
        CHECK(memcmp(c, d, sizeof(ll) * (size_t)(na + nb - 1)) == 0, "ntt %d %d", na, nb);
        convolution_mod(a, na, b, nb, c, 469762049LL, 3);
        for (int i = 0; i < na + nb - 1; i++) d[i] = 0;
        for (int i = 0; i < na; i++) for (int j = 0; j < nb; j++) d[i + j] = (d[i + j] + mod_norm(a[i], 469762049LL) * (b[j] % 469762049LL)) % 469762049LL;
        CHECK(memcmp(c, d, sizeof(ll) * (size_t)(na + nb - 1)) == 0, "ntt other mod");
    }
    int na = 1 << 18, nb = 1 << 18;
    ll *a = ALLOC(ll, na), *b = ALLOC(ll, nb), *c = ALLOC(ll, na + nb);
    for (int i = 0; i < na; i++) a[i] = rng_range(0, NTT_MOD - 1);
    for (int i = 0; i < nb; i++) b[i] = rng_range(0, NTT_MOD - 1);
    clock_t t0 = clock();
    convolution(a, na, b, nb, c);
    double ms = 1000.0 * (double)(clock() - t0) / CLOCKS_PER_SEC;
    for (int q = 0; q < 5; q++) {
        int k = (int)rng_range(0, na + nb - 2); ll s = 0;
        for (int i = 0; i <= k; i++) if (i < na && k - i < nb) s = (s + a[i] * b[k - i]) % NTT_MOD;
        CHECK(c[k] == s, "big ntt");
    }
    fprintf(stderr, "  (2^18 x 2^18 convolution: %.0f ms)\n", ms);
    free(a); free(b); free(c);
}

/* ---------------- strings ---------------- */
static int cmp_ll_t(const void *a, const void *b) { ll x = *(const ll *)a, y = *(const ll *)b; return (x > y) - (x < y); }
static char *g_sfx_s; static int g_sfx_n;
static int cmp_sfx(const void *a, const void *b) {
    int i = *(const int *)a, j = *(const int *)b;
    int r = strcmp(g_sfx_s + i, g_sfx_s + j);
    return r;
}
static void test_strings(void) {
    for (int it = 0; it < 300; it++) {
        Trie t; trie_init(&t);
        char words[60][8]; int wl_[60], cnt = 0; int alive[60];
        for (int q = 0; q < 200; q++) {
            int op = (int)rng_range(0, 3);
            char s[8]; int len = (int)rng_range(0, 5);
            for (int i = 0; i < len; i++) s[i] = (char)('a' + rng_range(0, 2));
            s[len] = 0;
            if (op == 0 && cnt < 60) { trie_insert(&t, s, len); memcpy(words[cnt], s, 8); wl_[cnt] = len; alive[cnt] = 1; cnt++; }
            else if (op == 1 && cnt) {
                int i = (int)rng_range(0, cnt - 1);
                if (alive[i]) { trie_erase(&t, words[i], wl_[i]); alive[i] = 0; }
            } else {
                int w = 0, p = 0;
                for (int i = 0; i < cnt; i++) if (alive[i]) { if (wl_[i] == len && memcmp(words[i], s, (size_t)len) == 0) w++; if (wl_[i] >= len && memcmp(words[i], s, (size_t)len) == 0) p++; }
                CHECK(trie_count_word(&t, s, len) == w && trie_count_prefix(&t, s, len) == p, "trie");
            }
        }
        trie_free(&t);
    }
    for (int it = 0; it < 200; it++) {
        XorTrie x; xt_init(&x);
        ll vals[200]; int n = 0;
        for (int q = 0; q < 300; q++) {
            int op = (int)rng_range(0, 2);
            if (op == 0 || n == 0) { ll v = it % 2 ? rng_range(0, 15) : rng_range(0, (1 << 30) - 1); if (n < 200) { xt_insert(&x, v); vals[n++] = v; } }
            else if (op == 1) { int i = (int)rng_range(0, n - 1); xt_erase(&x, vals[i]); vals[i] = vals[--n]; }
            if (n == 0) continue;
            ll v = it % 2 ? rng_range(0, 15) : rng_range(0, (1 << 30) - 1), mx = -1, mn = INF_LL; int less = 0;
            for (int i = 0; i < n; i++) { ll z = v ^ vals[i]; if (z > mx) mx = z; if (z < mn) mn = z; less += vals[i] < v; }
            CHECK(xt_max_xor(&x, v) == mx && xt_min_xor(&x, v) == mn && xt_count_less(&x, v) == less && x.cnt[0] == n, "xor trie");
            int k = (int)rng_range(0, n - 1); ll s[200]; memcpy(s, vals, sizeof(ll) * (size_t)n); qsort(s, (size_t)n, sizeof(ll), cmp_ll_t);
            CHECK(xt_kth(&x, k) == s[k], "xt_kth");
        }
        xt_free(&x);
    }
    char s[400];
    for (int it = 0; it < 500; it++) {
        int n = (int)rng_range(0, it < 400 ? 40 : 300), alpha = (int)rng_range(1, 4);
        for (int i = 0; i < n; i++) s[i] = (char)('a' + rng_range(0, alpha - 1));
        s[n] = 0;
        int sa[400], ref[400], lcp[400];
        suffix_array(s, n, sa);
        for (int i = 0; i < n; i++) ref[i] = i;
        g_sfx_s = s; g_sfx_n = n;
        qsort(ref, (size_t)n, sizeof(int), cmp_sfx);
        CHECK(n == 0 || memcmp(sa, ref, sizeof(int) * (size_t)n) == 0, "suffix array n=%d", n);
        if (n >= 2) {
            lcp_array(s, n, sa, lcp);
            for (int i = 0; i + 1 < n; i++) { int h = 0; while (sa[i] + h < n && sa[i + 1] + h < n && s[sa[i] + h] == s[sa[i + 1] + h]) h++; CHECK(lcp[i] == h, "lcp"); }
        }
        int ai[400]; for (int i = 0; i < n; i++) ai[i] = s[i] - 'a';
        int sa2[400]; suffix_array_int(ai, n, alpha, sa2);
        CHECK(n == 0 || memcmp(sa2, sa, sizeof(int) * (size_t)n) == 0, "suffix_array_int");
        if (n == 0 || n > 60) continue;
        int d1[400], d2[400]; manacher(s, n, d1, d2);
        int best = 0;
        for (int l = 0; l <= n; l++) for (int r = l; r <= n; r++) {
            bool p = true; for (int i = l, j = r - 1; i < j; i++, j--) if (s[i] != s[j]) { p = false; break; }
            CHECK(is_pal(d1, d2, l, r) == p, "is_pal %d %d", l, r);
            if (p && r - l > best) best = r - l;
        }
        int st; int lp = longest_pal(d1, d2, n, &st);
        CHECK(lp == best && is_pal(d1, d2, st, st + lp), "longest_pal");
    }
}

/* ---------------- geometry ---------------- */
static bool brute_seg(Pt a, Pt b, Pt c, Pt d) {   /* both segments non-degenerate */
    Pt r = pt_sub(b, a), s = pt_sub(d, c), ca = pt_sub(c, a);
    ll den = cross(r, s);
    if (den != 0) {
        ll tn = cross(ca, s), un = cross(ca, r);
        if (den < 0) { den = -den; tn = -tn; un = -un; }
        return 0 <= tn && tn <= den && 0 <= un && un <= den;
    }
    if (cross(ca, r) != 0) return false;
    ll L2 = dot(r, r), t1 = dot(pt_sub(c, a), r), t2 = dot(pt_sub(d, a), r);
    return max_ll(min_ll(t1, t2), 0) <= min_ll(max_ll(t1, t2), L2);
}
static double ang_(Pt p) { double a = atan2((double)p.y, (double)p.x); return (p.y == 0 && p.x < 0) ? -a : a; }
static void test_geometry(void) {
    for (int it = 0; it < 20000; it++) {
        int R = it % 2 ? 3 : 1000000000;
        Pt a = pt(rng_range(-R, R), rng_range(-R, R)), b = pt(rng_range(-R, R), rng_range(-R, R));
        Pt c = pt(rng_range(-R, R), rng_range(-R, R)), d = pt(rng_range(-R, R), rng_range(-R, R));
        if (pt_eq(a, b) || pt_eq(c, d)) continue;
        CHECK(seg_intersect(a, b, c, d) == brute_seg(a, b, c, d), "seg_intersect");
    }
    CHECK(seg_intersect(pt(1, 1), pt(1, 1), pt(0, 0), pt(2, 2)) && !seg_intersect(pt(3, 3), pt(3, 3), pt(0, 0), pt(2, 2)), "degenerate seg");
    for (int it = 0; it < 2000; it++) {
        int n = (int)rng_range(1, 40), R = it % 2 ? 5 : 1000000000;
        Pt p[45], h[46], orig[45];
        for (int i = 0; i < n; i++) orig[i] = p[i] = pt(rng_range(-R, R), rng_range(-R, R));
        int k = convex_hull(p, n, h);
        bool ok = k >= 1;
        for (int i = 0; i < k && ok; i++) {
            bool from = false; for (int j = 0; j < n; j++) if (pt_eq(orig[j], h[i])) from = true;
            if (!from) ok = false;
            if (k >= 3 && cross3(h[i], h[(i + 1) % k], h[(i + 2) % k]) <= 0) ok = false;   /* strictly convex, CCW */
        }
        if (k >= 3) for (int j = 0; j < n; j++) for (int i = 0; i < k; i++) if (cross3(h[i], h[(i + 1) % k], orig[j]) < 0) ok = false;
        if (k == 2) for (int j = 0; j < n; j++) if (!on_segment(orig[j], h[0], h[1])) ok = false;
        if (k == 1) for (int j = 0; j < n; j++) if (!pt_eq(orig[j], h[0])) ok = false;
        CHECK(ok, "convex hull k=%d", k);
        if (k >= 3) {
            CHECK(polygon_area2(h, k) > 0, "area sign");
            for (int q = 0; q < 20; q++) {
                Pt z = pt(rng_range(-R - 1, R + 1), rng_range(-R - 1, R + 1));
                if (q < 5) z = orig[rng_range(0, n - 1)];
                int in = 1;
                for (int i = 0; i < k; i++) { ll cr = cross3(h[i], h[(i + 1) % k], z); if (cr < 0) { in = -1; break; } if (cr == 0 && on_segment(z, h[i], h[(i + 1) % k])) in = 0; }
                CHECK(point_in_polygon(z, h, k) == in, "point_in_polygon");
            }
        }
    }
    Pt sq[4] = {{0, 0}, {4, 0}, {4, 4}, {0, 4}};
    CHECK(polygon_area2(sq, 4) == 32, "square area");
    Pt L[6] = {{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 4}, {0, 4}};   /* non-convex L shape */
    CHECK(point_in_polygon(pt(3, 3), L, 6) == -1 && point_in_polygon(pt(0, 2), L, 6) == 0 && point_in_polygon(pt(2, 1), L, 6) == 0, "L shape");
    for (int it = 0; it < 500; it++) {
        int n = (int)rng_range(1, 50); Pt p[50];
        for (int i = 0; i < n; i++) p[i] = pt(rng_range(-4, 4), rng_range(-4, 4));
        qsort(p, (size_t)n, sizeof(Pt), cmp_arg);
        bool ok = true; int i0 = 0;
        while (i0 < n && p[i0].x == 0 && p[i0].y == 0) i0++;
        for (int i = 0; i < i0; i++) if (p[i].x || p[i].y) ok = false;
        for (int i = i0 + 1; i < n; i++) if (ang_(p[i - 1]) > ang_(p[i]) + 1e-12) ok = false;
        CHECK(ok, "cmp_arg");
    }
}

/* ---------------- Mo ---------------- */
static int mo_a[2000], mo_cnt[2000], mo_cur, mo_ans[3000];
static void mo_add(int i) { if (mo_cnt[mo_a[i]]++ == 0) mo_cur++; }
static void mo_rem(int i) { if (--mo_cnt[mo_a[i]] == 0) mo_cur--; }
static void mo_rec(int q) { mo_ans[q] = mo_cur; }
static void test_mo(void) {
    for (int it = 0; it < 100; it++) {
        int n = (int)rng_range(1, 2000), q = (int)rng_range(1, 3000), V = (int)rng_range(1, 50);
        for (int i = 0; i < n; i++) mo_a[i] = (int)rng_range(0, V - 1);
        static int L[3000], R[3000];
        for (int i = 0; i < q; i++) { L[i] = (int)rng_range(0, n); R[i] = (int)rng_range(0, n); if (L[i] > R[i]) { int t = L[i]; L[i] = R[i]; R[i] = t; } }
        memset(mo_cnt, 0, sizeof mo_cnt); mo_cur = 0;
        mo_run(n, L, R, q, mo_add, mo_rem, mo_rec);
        for (int i = 0; i < q; i += 7) {
            static char seen[2000]; memset(seen, 0, (size_t)V); int d = 0;
            for (int j = L[i]; j < R[i]; j++) if (!seen[mo_a[j]]) { seen[mo_a[j]] = 1; d++; }
            CHECK(mo_ans[i] == d, "mo");
        }
    }
}

int main(void) {
    test_tree();     fprintf(stderr, "tree ok\n");
    test_scc();      fprintf(stderr, "scc / 2-sat / bellman-ford ok\n");
    test_flow();     fprintf(stderr, "maxflow / matching ok\n");
    test_math2();    fprintf(stderr, "sparse table / matrix / ntt ok\n");
    test_strings();  fprintf(stderr, "trie / suffix array / manacher ok\n");
    test_geometry(); fprintf(stderr, "geometry ok\n");
    test_mo();       fprintf(stderr, "mo ok\n");
    fprintf(stderr, fails ? "\n%d FAILURES\n" : "\nALL PASSED\n", fails);
    return fails != 0;
}
