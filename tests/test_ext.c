/* Stress tests for min-cost flow, wavelet matrix, persistent segment tree,
 * Aho-Corasick and linear recurrences (Kitamasa / Bostan-Mori / Berlekamp-Massey).
 *   gcc -std=c11 -O2 -Wall -Wextra -fsanitize=address,undefined tests/test_ext.c -o t4 -lm && ./t4
 */
#include "../lib/base.h"
#include "../lib/sort.h"
#include "../lib/min_cost_flow.h"
#include "../lib/wavelet_matrix.h"
#include "../lib/persistent_segment_tree.h"
#include "../lib/aho_corasick.h"
#include "../lib/matrix.h"
#include "../lib/linear_recurrence.h"
#include "../lib/geometry.h"
#include "../lib/geometry_real.h"
#include "../lib/segment_tree.h"

static int fails = 0;
static inline long long mulmod_s_(long long a, long long b, long long m) { return (long long)((unsigned __int128)a * (unsigned __int128)b % (unsigned __int128)m); }
#define CHECK(cond, ...) do { if (!(cond)) { fails++; fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); if (fails > 20) exit(1); } } while (0)

/* ---------------- min-cost flow ---------------- */
/* independent reference: successive shortest paths with Bellman-Ford, no potentials */
static long long ref_mcf(int n, int m, const int *eu, const int *ev, const long long *ec, const long long *ew, int s, int t, long long limit, long long *cost_out) {
    int E = 2 * m; int *to = NEW_ARRAY(int, E), *from = NEW_ARRAY(int, E); long long *cap = NEW_ARRAY(long long, E), *w = NEW_ARRAY(long long, E);
    for (int i = 0; i < m; i++) {
        from[2 * i] = eu[i]; to[2 * i] = ev[i]; cap[2 * i] = ec[i]; w[2 * i] = ew[i];
        from[2 * i + 1] = ev[i]; to[2 * i + 1] = eu[i]; cap[2 * i + 1] = 0; w[2 * i + 1] = -ew[i];
    }
    long long flow = 0, cost = 0, *d = NEW_ARRAY(long long, n); int *pe = NEW_ARRAY(int, n);
    while (flow < limit) {
        for (int i = 0; i < n; i++) { d[i] = LONG_LONG_INFINITY; pe[i] = -1; }
        d[s] = 0;
        for (int it = 0; it < n; it++) for (int e = 0; e < E; e++)
            if (cap[e] > 0 && d[from[e]] < LONG_LONG_INFINITY && d[from[e]] + w[e] < d[to[e]]) { d[to[e]] = d[from[e]] + w[e]; pe[to[e]] = e; }
        if (d[t] == LONG_LONG_INFINITY) break;
        long long f = limit - flow;
        for (int v = t; v != s; v = from[pe[v]]) f = minimum(f, cap[pe[v]]);
        for (int v = t; v != s; v = from[pe[v]]) { cap[pe[v]] -= f; cap[pe[v] ^ 1] += f; }
        flow += f; cost += f * d[t];
    }
    *cost_out = cost;
    free(to); free(from); free(cap); free(w); free(d); free(pe);
    return flow;
}
static void test_mcf(void) {
    /* 1) exhaustive: enumerate every integer flow on tiny graphs */
    for (int it = 0; it < 3000; it++) {
        int n = (int)random_range(2, 4), m = (int)random_range(1, 5), s = 0, t = n - 1;
        int eu[5], ev[5]; long long ec[5], ew[5];
        bool negok = it % 2;
        for (int i = 0; i < m; i++) {
            eu[i] = (int)random_range(0, n - 1); ev[i] = (int)random_range(0, n - 1);
            if (negok && eu[i] >= ev[i]) { if (eu[i] == ev[i]) ev[i] = (eu[i] + 1) % n; if (eu[i] > ev[i]) { int x = eu[i]; eu[i] = ev[i]; ev[i] = x; } }
            ec[i] = random_range(0, 2); ew[i] = negok ? random_range(-5, 5) : random_range(0, 5);
        }
        long long limit = random_range(0, 4);
        /* brute: min cost for each exact flow value F, over all assignments */
        long long best[16]; for (int F = 0; F < 16; F++) best[F] = LONG_LONG_INFINITY;
        int total = 1; for (int i = 0; i < m; i++) total *= (int)(ec[i] + 1);
        for (int code = 0; code < total; code++) {
            int x = code; long long fl[5], bal[4] = {0}, cost = 0;
            for (int i = 0; i < m; i++) { fl[i] = x % (ec[i] + 1); x /= (int)(ec[i] + 1); bal[eu[i]] -= fl[i]; bal[ev[i]] += fl[i]; cost += fl[i] * ew[i]; }
            bool ok = true; for (int v = 1; v < n - 1; v++) if (bal[v] != 0) ok = false;
            if (!ok || bal[t] < 0) continue;
            if (cost < best[bal[t]]) best[bal[t]] = cost;
        }
        long long maxf = 0; for (int F = 0; F < 16; F++) if (best[F] < LONG_LONG_INFINITY) maxf = F;
        long long want = minimum(limit, maxf);
        MinCostFlow f; min_cost_flow_init(&f, n);
        int id[5]; for (int i = 0; i < m; i++) id[i] = min_cost_flow_add_edge(&f, eu[i], ev[i], ec[i], ew[i]);
        long long cost, flow = min_cost_flow_solve(&f, s, t, limit, &cost);
        CHECK(flow == want && cost == best[want], "mcf exhaustive flow %lld/%lld cost %lld/%lld", flow, want, cost, best[want]);
        long long bal[4] = {0}, c2 = 0;
        for (int i = 0; i < m; i++) { long long fl = min_cost_flow_edge_flow(&f, id[i]); CHECK(fl >= 0 && fl <= ec[i], "edge flow range"); bal[eu[i]] -= fl; bal[ev[i]] += fl; c2 += fl * ew[i]; }
        CHECK(bal[t] == flow && c2 == cost, "edge flows consistent");
        min_cost_flow_free(&f);
    }
    /* 2) larger graphs against the Bellman-Ford reference */
    for (int it = 0; it < 400; it++) {
        int n = (int)random_range(2, 30), m = (int)random_range(1, 120), s = 0, t = n - 1;
        int *eu = NEW_ARRAY(int, m), *ev = NEW_ARRAY(int, m); long long *ec = NEW_ARRAY(long long, m), *ew = NEW_ARRAY(long long, m);
        bool negok = it % 2;
        for (int i = 0; i < m; i++) {
            eu[i] = (int)random_range(0, n - 1); ev[i] = (int)random_range(0, n - 1);
            if (negok) { if (eu[i] == ev[i]) ev[i] = (eu[i] + 1) % n; if (eu[i] > ev[i]) { int x = eu[i]; eu[i] = ev[i]; ev[i] = x; } }
            ec[i] = random_range(0, 20); ew[i] = negok ? random_range(-50, 50) : random_range(0, 100);
        }
        long long limit = it % 3 == 0 ? LONG_LONG_INFINITY : random_range(0, 60), rc, mc;
        long long rf = ref_mcf(n, m, eu, ev, ec, ew, s, t, limit, &rc);
        MinCostFlow f; min_cost_flow_init(&f, n);
        for (int i = 0; i < m; i++) min_cost_flow_add_edge(&f, eu[i], ev[i], ec[i], ew[i]);
        long long mf = min_cost_flow_solve(&f, s, t, limit, &mc);
        CHECK(mf == rf && mc == rc, "mcf vs reference: flow %lld/%lld cost %lld/%lld", mf, rf, mc, rc);
        min_cost_flow_free(&f); free(eu); free(ev); free(ec); free(ew);
    }
}

/* ---------------- wavelet + persistent segment tree ---------------- */
static int cmp_ll_t(const void *a, const void *b) { long long x = *(const long long *)a, y = *(const long long *)b; return (x > y) - (x < y); }
static void test_wavelet_pseg(void) {
    for (int it = 0; it < 400; it++) {
        int n = (int)random_range(1, 150);
        long long *a = NEW_ARRAY(long long, n), *tmp = NEW_ARRAY(long long, n);
        int kind = it % 4;
        for (int i = 0; i < n; i++) a[i] = kind == 0 ? random_range(0, 7) : kind == 1 ? random_range(0, 1000000) : kind == 2 ? random_range(0, (1LL << 61) - 1) : 0;
        WaveletMatrix W; wavelet_init(&W, a, n);
        for (int q = 0; q < 200; q++) {
            int l = (int)random_range(0, n - 1), r = (int)random_range(l + 1, n), len = r - l;
            memcpy(tmp, a + l, sizeof(long long) * (size_t)len);
            qsort(tmp, (size_t)len, sizeof(long long), cmp_ll_t);
            int k = (int)random_range(0, len - 1);
            CHECK(wavelet_kth_smallest(&W, l, r, k) == tmp[k] && wavelet_kth_largest(&W, l, r, k) == tmp[len - 1 - k], "wm kth");
            long long x = random_64bit() & 1 ? a[random_range(0, n - 1)] + random_range(-1, 1) : (long long)(random_64bit() >> 2);
            if (kind == 0) x = random_range(-2, 10);
            long long y = x + random_range(0, kind == 0 ? 6 : 500000);
            int less = 0, inr = 0; long long pv = -1, nv = -1;
            for (int i = l; i < r; i++) {
                if (a[i] < x) { less++; if (a[i] > pv) pv = a[i]; }
                else if (nv == -1 || a[i] < nv) nv = a[i];
                if (a[i] >= x && a[i] < y) inr++;
            }
            CHECK(wavelet_count_less(&W, l, r, x) == less, "wm count_less");
            CHECK(wavelet_range_count(&W, l, r, x, y) == inr, "wm range_freq");
            CHECK(wavelet_previous_value(&W, l, r, x) == pv && wavelet_next_value(&W, l, r, x) == nv, "wm prev/next");
        }
        wavelet_free(&W);

        /* persistent segment tree: range k-th + counting via versions */
        long long *c = NEW_ARRAY(long long, n); memcpy(c, a, sizeof(long long) * (size_t)n);
        int K = compress_long_long(c, n, NULL);
        PersistentSegmentTree p; persistent_tree_init(&p, K, it % 2 ? n : 1);   /* also exercise growth */
        int *root = NEW_ARRAY(int, n + 1);
        for (int i = 0; i < n; i++) root[i + 1] = persistent_tree_add(&p, root[i], (int)c[i], 1);
        for (int q = 0; q < 100; q++) {
            int l = (int)random_range(0, n - 1), r = (int)random_range(l + 1, n), len = r - l;
            memcpy(tmp, c + l, sizeof(long long) * (size_t)len);
            qsort(tmp, (size_t)len, sizeof(long long), cmp_ll_t);
            int k = (int)random_range(0, len - 1);
            CHECK(persistent_tree_kth(&p, root[l], root[r], k) == tmp[k], "pseg kth");
            int x = (int)random_range(0, K), cnt = 0;
            for (int i = l; i < r; i++) cnt += c[i] < x;
            CHECK(persistent_tree_sum(&p, root[r], 0, x) - persistent_tree_sum(&p, root[l], 0, x) == cnt, "pseg count");
        }
        persistent_tree_free(&p); free(root); free(c);
        free(a); free(tmp);
    }
    /* versions with arbitrary point adds: every old version must stay intact */
    for (int it = 0; it < 100; it++) {
        int n = (int)random_range(1, 40), V = 200;
        static long long val[201][40]; int ver[201];
        PersistentSegmentTree p; persistent_tree_init(&p, n, 10);
        memset(val[0], 0, sizeof(val[0])); ver[0] = 0;
        for (int v = 1; v <= V; v++) {
            int from = (int)random_range(0, v - 1), pos = (int)random_range(0, n - 1); long long d = random_range(-100, 100);
            ver[v] = persistent_tree_add(&p, ver[from], pos, d);
            memcpy(val[v], val[from], sizeof(val[0])); val[v][pos] += d;
        }
        bool ok = true;
        for (int q = 0; q < 2000; q++) {
            int v = (int)random_range(0, V), l = (int)random_range(0, n), r = (int)random_range(l, n); long long s = 0;
            for (int i = l; i < r; i++) s += val[v][i];
            if (persistent_tree_sum(&p, ver[v], l, r) != s) ok = false;
            int pos = (int)random_range(0, n - 1);
            if (persistent_tree_get(&p, ver[v], pos) != val[v][pos]) ok = false;
        }
        CHECK(ok, "pseg versions");
        persistent_tree_free(&p);
    }
}

/* ---------------- Aho-Corasick ---------------- */
static void test_aho(void) {
    for (int it = 0; it < 600; it++) {
        int np = (int)random_range(1, 12), alpha = (int)random_range(1, 3), n = (int)random_range(0, 300);
        char pats[12][8]; int pl[12];
        AhoCorasick ac; aho_corasick_init(&ac);
        for (int k = 0; k < np; k++) {
            pl[k] = (int)random_range(1, 6);
            for (int i = 0; i < pl[k]; i++) pats[k][i] = (char)('a' + random_range(0, alpha - 1));
            if (k > 0 && random_range(0, 4) == 0) { pl[k] = pl[k - 1]; memcpy(pats[k], pats[k - 1], 8); }   /* duplicate */
            CHECK(aho_corasick_add(&ac, pats[k], pl[k]) == k, "ac id");
        }
        aho_corasick_build(&ac);
        char *text = NEW_ARRAY(char, n);
        for (int i = 0; i < n; i++) text[i] = (char)('a' + random_range(0, alpha - 1));
        long long cnt[12], total = 0; aho_corasick_count_each(&ac, text, n, cnt);
        for (int k = 0; k < np; k++) {
            long long c = 0; for (int i = 0; i + pl[k] <= n; i++) if (memcmp(text + i, pats[k], (size_t)pl[k]) == 0) c++;
            CHECK(cnt[k] == c, "ac count_each pattern %d", k);
            total += c;
        }
        CHECK(aho_corasick_count_total(&ac, text, n) == total, "ac count_total");
        /* automaton DP check: number of length-L strings avoiding all patterns, vs brute force */
        int L = (int)random_range(0, 7);
        long long *dp = NEW_ARRAY(long long, ac.size), *nd = NEW_ARRAY(long long, ac.size);
        dp[0] = 1;
        for (int step = 0; step < L; step++) {
            memset(nd, 0, sizeof(long long) * (size_t)ac.size);
            for (int v = 0; v < ac.size; v++) if (dp[v]) for (int ch = 0; ch < alpha; ch++) {
                int u = ac.go[v][ch]; if (ac.match[u] == 0) nd[u] += dp[v];
            }
            memcpy(dp, nd, sizeof(long long) * (size_t)ac.size);
        }
        long long viaDP = 0; for (int v = 0; v < ac.size; v++) viaDP += dp[v];
        long long brute = 0; int tot = 1; for (int i = 0; i < L; i++) tot *= alpha;
        for (int code = 0; code < tot; code++) {
            char s[8]; int x = code; for (int i = 0; i < L; i++) { s[i] = (char)('a' + x % alpha); x /= alpha; }
            bool bad = false;
            for (int k = 0; k < np && !bad; k++) for (int i = 0; i + pl[k] <= L; i++) if (memcmp(s + i, pats[k], (size_t)pl[k]) == 0) { bad = true; break; }
            if (!bad) brute++;
        }
        CHECK(viaDP == brute, "ac automaton DP %lld vs %lld", viaDP, brute);
        free(dp); free(nd); free(text); aho_corasick_free(&ac);
    }
}

/* ---------------- linear recurrences ---------------- */
static void test_linrec(void) {
    for (int it = 0; it < 400; it++) {
        int d = (int)random_range(1, it < 300 ? 8 : 60);
        long long *a = NEW_ARRAY(long long, d), *c = NEW_ARRAY(long long, d);
        for (int i = 0; i < d; i++) { a[i] = random_range(-5, MOD + 5); c[i] = random_range(-5, MOD + 5); }
        int N = (int)random_range(0, 400);
        long long *seq = NEW_ARRAY(long long, N + d + 1);
        for (int i = 0; i < d; i++) seq[i] = mod_normalize(a[i], MOD);
        for (int i = d; i <= N; i++) { long long s = 0; for (int j = 0; j < d; j++) s = (s + mod_normalize(c[j], MOD) * seq[i - 1 - j]) % MOD; seq[i] = s; }
        CHECK(kitamasa(a, c, d, N) == seq[N], "kitamasa d=%d N=%d", d, N);
        CHECK(bostan_mori(a, c, d, N) == seq[N], "bostan_mori d=%d N=%d", d, N);   /* MOD == NTT_MOD here */
        /* huge N: Kitamasa vs Bostan-Mori vs matrix power */
        long long bigN = random_range(0, 1000000000000000000LL);
        long long k1 = kitamasa(a, c, d, bigN), k2 = bostan_mori(a, c, d, bigN);
        CHECK(k1 == k2, "kitamasa vs bostan_mori big N");
        if (d <= 8) {
            Matrix T = matrix_new(d);
            for (int j = 0; j < d; j++) MATRIX_AT(T, 0, j) = mod_normalize(c[j], MOD);
            for (int i = 1; i < d; i++) MATRIX_AT(T, i, i - 1) = 1;
            long long v[8], out[8];
            for (int i = 0; i < d; i++) v[i] = mod_normalize(a[d - 1 - i], MOD);   /* [a_{d-1}, ..., a_0] */
            long long want;
            if (bigN < d) want = mod_normalize(a[bigN], MOD);
            else { matrix_power_vector(&T, bigN - (d - 1), v, out); want = out[0]; }
            CHECK(k1 == want, "kitamasa vs matrix");
            matrix_free(&T);
        }
        /* Berlekamp-Massey recovers a generator from 2d terms */
        long long *first = NEW_ARRAY(long long, 2 * d + 50);
        for (int i = 0; i < 2 * d + 50; i++) {
            if (i < d) first[i] = mod_normalize(a[i], MOD);
            else { long long s = 0; for (int j = 0; j < d; j++) s = (s + mod_normalize(c[j], MOD) * first[i - 1 - j]) % MOD; first[i] = s; }
        }
        long long *cc = NEW_ARRAY(long long, 2 * d + 1);
        int L = berlekamp_massey(first, 2 * d, cc);
        CHECK(L <= d, "bm order %d > %d", L, d);
        bool ok = true;
        for (int i = L; i < 2 * d + 50; i++) { long long s = 0; for (int j = 0; j < L; j++) s = (s + cc[j] * first[i - 1 - j]) % MOD; if (s != first[i]) ok = false; }
        CHECK(ok, "bm recurrence reproduces the sequence");
        CHECK(guess_nth_term(first, 2 * d, bigN) == k1, "guess_nth_term");
        free(a); free(c); free(seq); free(first); free(cc);
    }
    long long fa[2] = {0, 1}, fc[2] = {1, 1};
    CHECK(kitamasa(fa, fc, 2, 90) == 2880067194370816120LL % MOD, "fib(90)");
    long long zeros[10] = {0}, cz[10];
    CHECK(berlekamp_massey(zeros, 10, cz) == 0 && guess_nth_term(zeros, 10, 123456789) == 0, "bm all zero");
    /* performance: order 1000 and 100000 */
    int d = 1000; long long *a = NEW_ARRAY(long long, d), *c = NEW_ARRAY(long long, d);
    for (int i = 0; i < d; i++) { a[i] = random_range(0, MOD - 1); c[i] = random_range(0, MOD - 1); }
    clock_t t0 = clock(); long long r1 = kitamasa(a, c, d, 1000000000000000000LL); double ms1 = 1000.0 * (double)(clock() - t0) / CLOCKS_PER_SEC;
    t0 = clock(); long long r2 = bostan_mori(a, c, d, 1000000000000000000LL); double ms2 = 1000.0 * (double)(clock() - t0) / CLOCKS_PER_SEC;
    CHECK(r1 == r2, "d=1000 agree");
    fprintf(stderr, "  (d = 1000, N = 1e18: kitamasa %.0f ms, bostan_mori %.0f ms)\n", ms1, ms2);
    free(a); free(c);
}


/* ---------------- additions from the review: hull_all, floor_sum, sieves, any-mod conv, float geometry, ctx search ---------------- */
static void test_review(void) {
    /* convex_hull_all: exactly the input points on the strict hull's boundary, in CCW order */
    for (int it = 0; it < 3000; it++) {
        int n = (int)random_range(1, 60), R = it % 3 == 0 ? 2 : (it % 3 == 1 ? 6 : 1000000000);
        Point p[64], q[64], h[66], hs[66];
        for (int i = 0; i < n; i++) p[i] = q[i] = make_point(random_range(-R, R), random_range(-R, R));
        if (it % 7 == 0) for (int i = 0; i < n; i++) p[i] = q[i] = make_point(i % 5, 2 * (i % 5) + 1);   /* all collinear */
        int k = convex_hull_all(p, n, h);
        memcpy(p, q, sizeof(Point) * (size_t)n);
        int ks = convex_hull(p, n, hs);
        /* distinct input points lying on the strict hull boundary */
        Point uq[64]; int nu = 0;
        for (int i = 0; i < n; i++) { bool dup = false; for (int j = 0; j < nu; j++) if (point_equal(uq[j], q[i])) dup = true; if (!dup) uq[nu++] = q[i]; }
        int onb = 0;
        for (int i = 0; i < nu; i++) {
            bool b = false;
            if (ks == 1) b = point_equal(uq[i], hs[0]);
            else if (ks == 2) b = on_segment(uq[i], hs[0], hs[1]);
            else for (int e = 0; e < ks; e++) if (on_segment(uq[i], hs[e], hs[(e + 1) % ks])) b = true;
            onb += b;
        }
        bool ok = (k == onb);
        for (int i = 0; i < k && ok; i++) for (int j = i + 1; j < k; j++) if (point_equal(h[i], h[j])) ok = false;
        if (ks >= 3 && ok) {          /* consecutive hull points lie on one strict edge, walking CCW */
            for (int i = 0; i < k && ok; i++) {
                Point a = h[i], b = h[(i + 1) % k]; bool found = false;
                for (int e = 0; e < ks; e++) {
                    Point u = hs[e], v = hs[(e + 1) % ks];
                    if (on_segment(a, u, v) && on_segment(b, u, v) && dot(point_subtract(b, a), point_subtract(v, u)) > 0) found = true;
                }
                if (!found) ok = false;
            }
        }
        CHECK(ok, "convex_hull_all k=%d onb=%d ks=%d", k, onb, ks);
    }
    /* floor_sum vs brute force */
    for (int it = 0; it < 20000; it++) {
        long long n = random_range(0, 60), m = random_range(1, 50), a = random_range(-100, 100), b = random_range(-100, 100), br = 0;
        for (long long i = 0; i < n; i++) br += floor_div(a * i + b, m);
        CHECK(floor_sum(n, m, a, b) == br, "floor_sum %lld %lld %lld %lld", n, m, a, b);
    }
    CHECK(floor_sum(1000000000LL, 999999937LL, 999999929LL, 123456789LL) > 0, "floor_sum big");
    /* sieves */
    sieve_init(2000000);
    int cnt; int *ps = sieve_primes(2000000, &cnt);
    bool same = cnt == prime_count;
    for (int i = 0; i < cnt && same; i++) if (ps[i] != primes[i]) same = false;
    CHECK(same, "sieve_primes vs sieve_init");
    for (int x = 0; x <= 3000; x++) { int c = 0; for (int i = 0; i < prime_count && primes[i] <= x; i++) c++; CHECK(count_primes(x) == c, "count_primes %d", x); }
    CHECK(count_primes(2000000) == prime_count, "count_primes 2e6");
    CHECK(count_primes(10000000000LL) == 455052511LL && count_primes(1000000000000LL) == 37607912018LL, "pi(1e10), pi(1e12)");
    free(ps);
    for (int n = 0; n < 40; n++) { int c2; int *q2 = sieve_primes(n, &c2); int c = 0; for (int x = 2; x <= n; x++) if (is_prime(x)) c++; CHECK(c2 == c, "sieve_primes small %d", n); free(q2); }
    /* any-mod and exact convolution */
    for (int it = 0; it < 200; it++) {
        int na = (int)random_range(1, it < 100 ? 60 : 700), nb = (int)random_range(1, it < 100 ? 60 : 700);
        long long *a = NEW_ARRAY(long long, na), *b = NEW_ARRAY(long long, nb), *c = NEW_ARRAY(long long, na + nb), *d = NEW_ARRAY(long long, na + nb);
        long long mod = it % 3 == 0 ? 1000000007LL : (it % 3 == 1 ? random_range(1, 2147483647LL) : 2147483647LL);
        for (int i = 0; i < na; i++) a[i] = random_range(-3000000000LL, 3000000000LL);
        for (int i = 0; i < nb; i++) b[i] = random_range(-3000000000LL, 3000000000LL);
        convolution_any_mod(a, na, b, nb, c, mod);
        for (int i = 0; i < na + nb - 1; i++) d[i] = 0;
        for (int i = 0; i < na; i++) for (int j = 0; j < nb; j++) d[i + j] = (long long)(((unsigned __int128)0 + (unsigned long long)((d[i + j] + (long long)(mulmod_s_(mod_normalize(a[i], mod), mod_normalize(b[j], mod), mod))) % mod)));
        CHECK(memcmp(c, d, sizeof(long long) * (size_t)(na + nb - 1)) == 0, "convolution_any_mod mod=%lld", mod);
        /* exact: keep |a|,|b| small enough that every true value fits in long long */
        /* every true value must fit in long long: |a| * |b| * min(na, nb) < 2^63 */
        long long ra = it % 2 ? 100000000LL : 1000000000000LL, rb = it % 2 ? 100000000LL : 1000LL;
        for (int i = 0; i < na; i++) a[i] = random_range(-ra, ra);
        for (int i = 0; i < nb; i++) b[i] = random_range(-rb, rb);
        if (it == 199) { na = nb = 1; a[0] = 3037000499LL; b[0] = -3037000499LL; }   /* ~ -2^63 + small */
        convolution_exact(a, na, b, nb, c);
        bool ok = true;
        for (int k = 0; k < na + nb - 1 && ok; k++) {
            __int128 t = 0;
            for (int i = 0; i < na; i++) if (k - i >= 0 && k - i < nb) t += (__int128)a[i] * b[k - i];
            if ((__int128)c[k] != t) ok = false;
        }
        CHECK(ok, "convolution_exact");
        free(a); free(b); free(c); free(d);
    }
    /* float geometry: consistency checks against exact / brute-force computations */
    for (int it = 0; it < 20000; it++) {
        RealPoint a = make_real_point((double)random_range(-1000, 1000), (double)random_range(-1000, 1000)), b = make_real_point((double)random_range(-1000, 1000), (double)random_range(-1000, 1000));
        RealPoint c = make_real_point((double)random_range(-1000, 1000), (double)random_range(-1000, 1000)), d = make_real_point((double)random_range(-1000, 1000), (double)random_range(-1000, 1000));
        if (real_point_equal(a, b) || real_point_equal(c, d)) continue;
        /* projection is on the line and orthogonal */
        RealPoint pr = project_real(c, a, b);
        CHECK(fabs(cross_at_real(a, b, pr)) < 1e-6 * distance_real(a, b) + 1e-6 && fabs(dot_real(real_point_subtract(c, pr), real_point_subtract(b, a))) < 1e-5, "project_real");
        CHECK(fabs(distance_real(c, pr) - distance_point_line_real(c, a, b)) < 1e-6, "dist_point_line");
        RealPoint rf = reflect_real(c, a, b);
        CHECK(fabs(distance_point_line_real(rf, a, b) - distance_point_line_real(c, a, b)) < 1e-6, "reflect_real");
        /* line intersection lies on both lines */
        RealPoint q;
        if (line_intersection_real(a, b, c, d, &q))
            CHECK(distance_point_line_real(q, a, b) < 1e-5 && distance_point_line_real(q, c, d) < 1e-5, "line_intersection_real");
        /* segment intersection agrees with the exact integer version */
        Point A = make_point((long long)a.x, (long long)a.y), B = make_point((long long)b.x, (long long)b.y), C = make_point((long long)c.x, (long long)c.y), D = make_point((long long)d.x, (long long)d.y);
        CHECK(segments_intersect_real(a, b, c, d) == segments_intersect(A, B, C, D), "segments_intersect_real");
        /* point-segment and segment-segment distance vs dense sampling */
        if (it % 10 == 0) {
            double best = 1e18, best2 = 1e18;
            for (int s2 = 0; s2 <= 2000; s2++) {
                RealPoint x = real_point_add(a, real_point_scale(real_point_subtract(b, a), s2 / 2000.0));
                double t = distance_real(c, x); if (t < best) best = t;
                double t2 = distance_point_segment_real(x, c, d); if (t2 < best2) best2 = t2;
            }
            double step = distance_real(a, b) / 2000.0;
            CHECK(distance_point_segment_real(c, a, b) <= best + 1e-6 && distance_point_segment_real(c, a, b) >= best - step, "distance_point_segment_real");
            CHECK(distance_segments_real(a, b, c, d) <= best2 + 1e-6 && distance_segments_real(a, b, c, d) >= best2 - step, "distance_segments_real");
        }
        /* circles */
        double r = (double)random_range(1, 800), r2 = (double)random_range(1, 800);
        RealPoint out[2];
        int k = circle_line_intersection_real(c, r, a, b, out);
        double dl = distance_point_line_real(c, a, b);
        CHECK(k == (dl > r + 1e-9 ? 0 : (fabs(dl - r) <= 1e-9 ? 1 : 2)), "circle_line count");
        for (int i = 0; i < k && k <= 2; i++) CHECK(fabs(distance_real(out[i], c) - r) < 1e-6 && distance_point_line_real(out[i], a, b) < 1e-6, "circle_line point");
        k = circle_circle_intersection_real(c, r, d, r2, out);
        double dd = distance_real(c, d);
        int want = (dd > r + r2 + 1e-9 || fabs(r - r2) > dd + 1e-9) ? 0 : ((fabs(dd - r - r2) <= 1e-9 || fabs(fabs(r - r2) - dd) <= 1e-9) ? 1 : 2);
        CHECK(k == want, "circle_circle count %d vs %d", k, want);
        for (int i = 0; i < k && k <= 2; i++) CHECK(fabs(distance_real(out[i], c) - r) < 1e-6 && fabs(distance_real(out[i], d) - r2) < 1e-6, "circle_circle point");
    }
    RealPoint sq[4] = {{0, 0}, {4, 0}, {4, 4}, {0, 4}};
    CHECK(fabs(polygon_area_real(sq, 4) - 16) < 1e-12 && point_in_polygon_real(make_real_point(2, 2), sq, 4) == 1 && point_in_polygon_real(make_real_point(4, 1), sq, 4) == 0 && point_in_polygon_real(make_real_point(5, 1), sq, 4) == -1, "polygon f");
    RealPoint o2[2];
    CHECK(circle_circle_intersection_real(make_real_point(0, 0), 5, make_real_point(0, 0), 5, o2) == 3 && circle_circle_intersection_real(make_real_point(0, 0), 1, make_real_point(2, 0), 1, o2) == 1 && fabs(o2[0].x - 1) < 1e-9, "circle special cases");
}

/* segment tree search with a context pointer */
static inline long long op_s(long long a, long long b) { return a + b; }
static inline long long e_s(void) { return 0; }
DEFINE_SEGMENT_TREE(SegS, long long, op_s, e_s)
static long long g_lim2;
static bool le_glob(long long s) { return s <= g_lim2; }
static bool le_ctx(long long s, void *ctx) { return s <= *(long long *)ctx; }
static void test_ctx(void) {
    for (int it = 0; it < 200; it++) {
        int n = (int)random_range(0, 70); long long a[70]; for (int i = 0; i < n; i++) a[i] = random_range(0, 9);
        SegS t; SegS_init(&t, n, a);
        for (int q = 0; q < 100; q++) {
            long long lim = random_range(0, 120); g_lim2 = lim;
            int l = (int)random_range(0, n), r = (int)random_range(0, n);
            CHECK(SegS_max_right_ctx(&t, l, le_ctx, &lim) == SegS_max_right(&t, l, le_glob), "max_right_ctx");
            CHECK(SegS_min_left_ctx(&t, r, le_ctx, &lim) == SegS_min_left(&t, r, le_glob), "min_left_ctx");
        }
        SegS_free(&t);
    }
}

int main(void) {
    test_review();       fprintf(stderr, "hull_all / floor_sum / sieves / any-mod conv / float geometry ok\n");
    test_ctx();          fprintf(stderr, "max_right_ctx ok\n");
    test_mcf();          fprintf(stderr, "min-cost flow ok\n");
    test_wavelet_pseg(); fprintf(stderr, "wavelet / persistent segment tree ok\n");
    test_aho();          fprintf(stderr, "aho-corasick ok\n");
    test_linrec();       fprintf(stderr, "kitamasa / bostan-mori / berlekamp-massey ok\n");
    fprintf(stderr, fails ? "\n%d FAILURES\n" : "\nALL PASSED\n", fails);
    return fails != 0;
}
