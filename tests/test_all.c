/* Stress tests for the core modules, each against a brute-force solution. Run after changing a module:
 *   gcc -std=c11 -O2 -Wall -Wextra -fsanitize=address,undefined tests/test_all.c -o t -lm && ./t
 */
#include "../lib/base.h"
#include "../lib/vector.h"
#include "../lib/sort.h"
#include "../lib/number_theory.h"
#include "../lib/union_find.h"
#include "../lib/fenwick_tree.h"
#include "../lib/segment_tree.h"
#include "../lib/lazy_segment_tree.h"
#include "../lib/heap.h"
#include "../lib/hashmap.h"
#include "../lib/graph.h"
#include "../lib/string_algorithms.h"

static int fails = 0;
#define CHECK(cond, ...) do { if (!(cond)) { fails++; fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); if (fails > 20) exit(1); } } while (0)

/* ---- monoids for the segment trees ---- */
static inline long long op_min(long long a, long long b) { return a < b ? a : b; }
static inline long long e_min(void) { return LONG_LONG_INFINITY; }
static inline long long op_sum(long long a, long long b) { return a + b; }
static inline long long e_sum(void) { return 0; }
DEFINE_SEGMENT_TREE(MinSeg, long long, op_min, e_min)
DEFINE_SEGMENT_TREE(SumSeg, long long, op_sum, e_sum)
static long long g_lim;
static bool pred_le(long long s) { return s <= g_lim; }

/* ---- lazyseg ---- */
static inline long long map_add(long long f, long long x) { return x == LONG_LONG_INFINITY ? x : x + f; }
static inline long long comp_add(long long f, long long g) { return f + g; }
static inline long long id_add(void) { return 0; }
DEFINE_LAZY_SEGMENT_TREE(AddMin, long long, long long, op_min, e_min, map_add, comp_add, id_add)

typedef struct { long long sum, len; } S2;
typedef struct { bool has; long long v; } F2;
static inline S2 op2(S2 a, S2 b) { S2 r; r.sum = a.sum + b.sum; r.len = a.len + b.len; return r; }
static inline S2 e2(void) { S2 r; r.sum = 0; r.len = 0; return r; }
static inline S2 map2(F2 f, S2 x) { if (!f.has) return x; S2 r; r.sum = f.v * x.len; r.len = x.len; return r; }
static inline F2 comp2(F2 f, F2 g) { return f.has ? f : g; }
static inline F2 id2(void) { F2 r; r.has = false; r.v = 0; return r; }
DEFINE_LAZY_SEGMENT_TREE(AssignSum, S2, F2, op2, e2, map2, comp2, id2)

typedef struct { int x, y; } P;
DEFINE_VECTOR(VecP, P)

static long long bs_target;
static bool bs_ok(long long x) { return x * x <= bs_target; }
static bool bs_ok2(long long x) { return x * x >= bs_target; }

static void test_sort(void) {
    for (int it = 0; it < 300; it++) {
        int n = (int)random_range(0, it < 150 ? 50 : 3000);
        long long *a = NEW_ARRAY(long long, n), *b = NEW_ARRAY(long long, n);
        for (int i = 0; i < n; i++) {
            long long r = random_range(0, 9);
            a[i] = r == 0 ? LLONG_MIN : r == 1 ? LLONG_MAX : (it % 3 == 0 ? random_range(-5, 5) : (long long)random_64bit());
            b[i] = a[i];
        }
        sort_long_long(a, n);
        qsort(b, (size_t)n, sizeof(long long), compare_long_long);
        CHECK(n == 0 || memcmp(a, b, sizeof(long long) * (size_t)n) == 0, "sort_long_long n=%d", n);
        for (int q = 0; q < 20 && n; q++) {
            long long x = a[random_range(0, n - 1)]; long long dlt = random_range(-1, 1); if (!((x == LLONG_MAX && dlt > 0) || (x == LLONG_MIN && dlt < 0))) x += dlt;
            int lb = 0; while (lb < n && a[lb] < x) lb++;
            int ub = 0; while (ub < n && a[ub] <= x) ub++;
            CHECK(lower_bound_long_long(a, n, x) == lb && upper_bound_long_long(a, n, x) == ub, "bounds");
        }
        int m = unique_long_long(b, n), m2 = 0;
        for (int i = 0; i < n; i++) if (i == 0 || a[i] != a[i - 1]) m2++;
        CHECK(m == m2, "unique");
        free(a); free(b);
    }
    long long c[6] = {50, -3, 50, 7, 1000000000000LL, -3}, vals[6];
    int k = compress_long_long(c, 6, vals);
    CHECK(k == 4 && c[0] == 2 && c[1] == 0 && c[3] == 1 && c[4] == 3 && vals[3] == 1000000000000LL, "compress");
    int ia[5] = {5, -1, 3, 3, 0};
    sort_int(ia, 5);
    CHECK(ia[0] == -1 && ia[4] == 5, "sort_int");
    for (int it = 0; it < 1000; it++) {
        bs_target = random_range(0, 1000000000000LL);
        long long r = binary_search_last_true(0, 2000000, bs_ok);
        CHECK(r == integer_sqrt(bs_target), "binary_search_last_true");
        long long f = binary_search_first_true(0, 2000000, bs_ok2);
        CHECK(f == (r * r == bs_target ? r : r + 1), "binary_search_first_true");
    }
}

static void test_math(void) {
    for (int it = 0; it < 2000; it++) {
        long long a = random_range(-1000000, 1000000), b = random_range(-1000000, 1000000), x, y;
        long long g = gcd(a, b);
        long long gg = 0; for (long long d = 1; d <= 2000; d++) if (a % d == 0 && b % d == 0) gg = d;
        if (llabs(a) <= 2000 || llabs(b) <= 2000) CHECK(g == gg || (a == 0 && b == 0), "gcd %lld %lld", a, b);
        if (a > 0 && b > 0) { long long d = extended_gcd(a, b, &x, &y); CHECK(d == g && a * x + b * y == d, "extgcd"); }
        long long m = random_range(2, 1000000);
        long long inv = mod_inverse_with(a, m);
        if (gcd(a, m) == 1) CHECK(inv >= 0 && mod_normalize(a, m) * inv % m == 1 % m, "inv"); else CHECK(inv == -1, "inv none");
    }
    CHECK(mod_pow(2, MOD - 1) == 1, "fermat");
    CHECK(mod_inverse(3) * 3 % MOD == 1, "inv mod");
    combination_init(1000);
    static long long pas[61][61];
    for (int i = 0; i <= 60; i++) for (int j = 0; j <= i; j++) pas[i][j] = (j == 0 || j == i) ? 1 : (pas[i - 1][j - 1] + pas[i - 1][j]) % MOD;
    for (int i = 0; i <= 60; i++) for (int j = -1; j <= i + 1; j++) CHECK(binomial(i, j) == ((j < 0 || j > i) ? 0 : pas[i][j]), "binomial %d %d", i, j);
    CHECK(combinations_with_repetition(3, 2) == 6 && permutations(5, 2) == 20, "combinations_with_repetition/permutations");
    sieve_init(100000);
    for (int x = 0; x <= 100000; x++) {
        bool p = x >= 2; for (int d = 2; (long long)d * d <= x; d++) if (x % d == 0) { p = false; break; }
        CHECK(is_prime_small(x) == p, "sieve %d", x);
        CHECK(is_prime(x) == p, "MR small %d", x);
    }
    CHECK(prime_count == 9592, "pi(1e5)");
    int pp[20], ee[20]; int k = factorize_small(360, pp, ee);
    CHECK(k == 3 && pp[0] == 2 && ee[0] == 3 && pp[1] == 3 && ee[1] == 2 && pp[2] == 5, "factorize_small");
    long long lp[20]; k = factorize(600851475143LL, lp, ee);
    CHECK(k == 4 && lp[3] == 6857, "factorize");
    CHECK(is_prime(1000000007LL) && is_prime(998244353LL) && is_prime(2305843009213693951LL), "MR primes");
    CHECK(!is_prime(3215031751LL) && !is_prime(1000000007LL * 998244353LL) && !is_prime(4759123141LL * 1LL), "MR composites");
    CHECK(is_prime(9223372036854775783LL), "MR max prime");
    for (int it = 0; it < 5000; it++) {
        unsigned long long a = random_64bit(), b = random_64bit(), m = random_64bit() | 1;
#ifdef __SIZEOF_INT128__
        CHECK(mod_multiply_64bit(a, b, m) == (unsigned long long)((unsigned __int128)a * b % m), "mod_multiply_64bit");
#endif
        long long n = (long long)(random_64bit() >> 1); if (it % 2) n = random_range(0, 1000000);
        long long r = integer_sqrt(n);
        CHECK(r >= 0 && r <= n / (r ? r : 1) && (r + 1) > n / (r + 1), "isqrt %lld", n);
    }
    CHECK(floor_div(-7, 2) == -4 && ceil_div(-7, 2) == -3 && floor_div(7, -2) == -4 && ceil_div(7, 2) == 4, "div");
}

static void test_dsu_bit(void) {
    for (int it = 0; it < 200; it++) {
        int n = (int)random_range(1, 60);
        UnionFind d; union_find_init(&d, n);
        int lab[64]; for (int i = 0; i < n; i++) lab[i] = i;
        for (int q = 0; q < 100; q++) {
            int a = (int)random_range(0, n - 1), b = (int)random_range(0, n - 1);
            if (random_64bit() & 1) {
                bool diff = lab[a] != lab[b];
                CHECK(union_find_unite(&d, a, b) == diff, "unite");
                int la = lab[a], lb = lab[b]; for (int i = 0; i < n; i++) if (lab[i] == lb) lab[i] = la;
            } else {
                CHECK(union_find_same(&d, a, b) == (lab[a] == lab[b]), "same");
                int sz = 0; for (int i = 0; i < n; i++) sz += lab[i] == lab[a];
                CHECK(union_find_size(&d, a) == sz, "size");
            }
        }
        int component_count = 0; for (int i = 0; i < n; i++) { bool first = true; for (int j = 0; j < i; j++) if (lab[j] == lab[i]) first = false; component_count += first; }
        CHECK(d.components == component_count, "components");
        union_find_free(&d);

        long long arr[64]; for (int i = 0; i < n; i++) arr[i] = random_range(0, 10);
        FenwickTree b; fenwick_build(&b, arr, n);
        for (int q = 0; q < 100; q++) {
            int i = (int)random_range(0, n - 1); long long x = random_range(0, 10);
            arr[i] += x; fenwick_add(&b, i, x);
            int l = (int)random_range(0, n), r = (int)random_range(0, n); if (l > r) { int t = l; l = r; r = t; }
            long long s = 0; for (int j = l; j < r; j++) s += arr[j];
            CHECK(fenwick_range_sum(&b, l, r) == s, "bit range");
            long long w = random_range(1, 300); long long acc = 0; int k = 0;
            while (k < n && acc + arr[k] < w) { acc += arr[k]; k++; }
            CHECK(fenwick_lower_bound(&b, w) == k, "bit lower_bound w=%lld got %d want %d", w, fenwick_lower_bound(&b, w), k);
        }
        fenwick_free(&b);
    }
}

static void test_seg(void) {
    for (int it = 0; it < 300; it++) {
        int n = (int)random_range(0, 70);
        long long a[80]; for (int i = 0; i < n; i++) a[i] = random_range(-20, 20);
        MinSeg mn; MinSeg_init(&mn, n, a);
        long long pos[80]; for (int i = 0; i < n; i++) pos[i] = random_range(0, 10);
        SumSeg sm; SumSeg_init(&sm, n, pos);
        for (int q = 0; q < 200; q++) {
            int t = (int)random_range(0, 3);
            if (t == 0 && n) {
                int p = (int)random_range(0, n - 1); a[p] = random_range(-20, 20); MinSeg_set(&mn, p, a[p]);
                pos[p] = random_range(0, 10); SumSeg_set(&sm, p, pos[p]);
                CHECK(MinSeg_get(&mn, p) == a[p], "get");
            } else if (t == 1) {
                int l = (int)random_range(0, n), r = (int)random_range(0, n); if (l > r) { int tt = l; l = r; r = tt; }
                long long m = LONG_LONG_INFINITY, s = 0; for (int i = l; i < r; i++) { if (a[i] < m) m = a[i]; s += pos[i]; }
                CHECK(MinSeg_query(&mn, l, r) == m, "min prod");
                CHECK(SumSeg_query(&sm, l, r) == s, "sum prod");
            } else {
                g_lim = random_range(0, 120);
                int l = (int)random_range(0, n);
                long long s = 0; int r = l; while (r < n && s + pos[r] <= g_lim) { s += pos[r]; r++; }
                CHECK(SumSeg_max_right(&sm, l, pred_le) == r, "max_right");
                int rr = (int)random_range(0, n);
                s = 0; int ll_ = rr; while (ll_ > 0 && s + pos[ll_ - 1] <= g_lim) { s += pos[ll_ - 1]; ll_--; }
                CHECK(SumSeg_min_left(&sm, rr, pred_le) == ll_, "min_left");
            }
        }
        MinSeg_free(&mn); SumSeg_free(&sm);
    }
    for (int it = 0; it < 300; it++) {
        int n = (int)random_range(1, 70);
        long long a[80]; for (int i = 0; i < n; i++) a[i] = random_range(-100, 100);
        AddMin t; AddMin_init(&t, n, a);
        S2 init[80]; long long b[80];
        for (int i = 0; i < n; i++) { b[i] = random_range(-5, 5); init[i].sum = b[i]; init[i].len = 1; }
        AssignSum u; AssignSum_init(&u, n, init);
        for (int q = 0; q < 300; q++) {
            int l = (int)random_range(0, n), r = (int)random_range(0, n); if (l > r) { int tt = l; l = r; r = tt; }
            int typ = (int)random_range(0, 4);
            if (typ == 0) { long long f = random_range(-10, 10); AddMin_apply(&t, l, r, f); for (int i = l; i < r; i++) a[i] += f; }
            else if (typ == 1) { long long m = LONG_LONG_INFINITY; for (int i = l; i < r; i++) if (a[i] < m) m = a[i]; CHECK(AddMin_query(&t, l, r) == m, "lazy min"); }
            else if (typ == 2) { F2 f; f.has = true; f.v = random_range(-9, 9); AssignSum_apply(&u, l, r, f); for (int i = l; i < r; i++) b[i] = f.v; }
            else if (typ == 3) { long long s = 0; for (int i = l; i < r; i++) s += b[i]; CHECK(AssignSum_query(&u, l, r).sum == s, "assign sum"); }
            else {
                int p = (int)random_range(0, n - 1);
                CHECK(AddMin_get(&t, p) == a[p], "lazy get");
                long long f = random_range(-3, 3); AddMin_apply_point(&t, p, f); a[p] += f;
                S2 v; v.sum = 7; v.len = 1; AssignSum_set(&u, p, v); b[p] = 7;
            }
        }
        AddMin_free(&t); AssignSum_free(&u);
    }
}

static void test_heap_vec_hash(void) {
    for (int it = 0; it < 200; it++) {
        MinHeapLongLong h = ZERO_INIT; MaxHeapLongLong H = ZERO_INIT;
        VecLongLong ref = ZERO_INIT;
        for (int q = 0; q < 300; q++) {
            if (ref.n == 0 || random_range(0, 2)) {
                long long x = random_range(-50, 50); MinHeapLongLong_push(&h, x); MaxHeapLongLong_push(&H, x); VecLongLong_push(&ref, x);
            } else {
                int mi = 0, ma = 0; for (int i = 1; i < ref.n; i++) { if (ref.a[i] < ref.a[mi]) mi = i; if (ref.a[i] > ref.a[ma]) ma = i; }
                CHECK(MinHeapLongLong_top(&h) == ref.a[mi] && MaxHeapLongLong_top(&H) == ref.a[ma], "heap top");
                long long x = MinHeapLongLong_pop(&h); CHECK(x == ref.a[mi], "heap pop");
                ref.a[mi] = ref.a[ref.n - 1]; ref.n--;
                /* keep both heaps in sync: rebuild the max heap */
                MaxHeapLongLong_clear(&H); for (int i = 0; i < ref.n; i++) MaxHeapLongLong_push(&H, ref.a[i]);
            }
            CHECK(h.n == ref.n, "heap size");
        }
        MinHeapLongLong_free(&h); MaxHeapLongLong_free(&H); VecLongLong_free(&ref);
    }
    VecP vp = ZERO_INIT;
    for (int i = 0; i < 1000; i++) { P p; p.x = i; p.y = -i; VecP_push(&vp, p); }
    VecP_reverse(&vp);
    CHECK(vp.n == 1000 && vp.a[0].x == 999 && VecP_back(&vp).y == 0, "vec");
    VecP_free(&vp);

    for (int it = 0; it < 50; it++) {
        HashMap m; hashmap_init(&m, (int)random_range(0, 10));
        long long ref[200]; bool has[200]; memset(has, 0, sizeof has);
        long long keyof[200]; for (int i = 0; i < 200; i++) keyof[i] = (long long)(random_64bit() % 1000) * 1000003LL - 500000000LL + i;  /* distinct keys */
        for (int q = 0; q < 5000; q++) {
            int i = (int)random_range(0, 199); long long k = keyof[i];
            int t = (int)random_range(0, 3);
            if (t == 0) { *hashmap_at(&m, k) += 5; if (!has[i]) { has[i] = true; ref[i] = 0; } ref[i] += 5; }
            else if (t == 1) { CHECK(hashmap_erase(&m, k) == has[i], "erase ret"); has[i] = false; }
            else { long long *p = hashmap_find(&m, k); CHECK((p != NULL) == has[i] && (!p || *p == ref[i]), "find"); }
            int cnt = 0; for (int j = 0; j < 200; j++) cnt += has[j];
            CHECK(m.size == cnt, "hm size");
        }
        hashmap_free(&m);
    }
    /* many structured keys, delete half, query again */
    HashMap m; hashmap_init(&m, 0);
    for (long long i = 0; i < 200000; i++) hashmap_set(&m, i * 1024, i);
    for (long long i = 0; i < 200000; i += 2) hashmap_erase(&m, i * 1024);
    bool ok = m.size == 100000;
    for (long long i = 0; i < 200000; i++) { long long v = hashmap_get(&m, i * 1024, -1); if (v != ((i & 1) ? i : -1)) ok = false; }
    CHECK(ok, "hm bulk");
    hashmap_free(&m);
}

static void test_graph(void) {
    for (int it = 0; it < 300; it++) {
        int n = (int)random_range(1, 25), mm = (int)random_range(0, 60);
        bool directed = random_64bit() & 1, zero_one = it % 3 == 0;
        Edge *es = NEW_ARRAY(Edge, mm);
        for (int i = 0; i < mm; i++) es[i] = make_edge((int)random_range(0, n - 1), (int)random_range(0, n - 1), zero_one ? random_range(0, 1) : random_range(0, 20));
        Graph g; graph_build(&g, n, es, mm, directed);
        static long long fw[30][30];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) fw[i][j] = i == j ? 0 : LONG_LONG_INFINITY;
        for (int i = 0; i < mm; i++) {
            if (es[i].weight < fw[es[i].u][es[i].v]) fw[es[i].u][es[i].v] = es[i].weight;
            if (!directed && es[i].weight < fw[es[i].v][es[i].u]) fw[es[i].v][es[i].u] = es[i].weight;
        }
        for (int k = 0; k < n; k++) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
            if (fw[i][k] < LONG_LONG_INFINITY && fw[k][j] < LONG_LONG_INFINITY && fw[i][k] + fw[k][j] < fw[i][j]) fw[i][j] = fw[i][k] + fw[k][j];
        int src = (int)random_range(0, n - 1);
        long long dist[30]; int prev[30], path[30];
        dijkstra(&g, src, dist, prev);
        for (int v = 0; v < n; v++) {
            CHECK(dist[v] == fw[src][v], "dijkstra");
            if (dist[v] < LONG_LONG_INFINITY) {
                int len = restore_path(prev, src, v, path);
                CHECK(len >= 1 && path[0] == src && path[len - 1] == v, "path");
            }
        }
        if (zero_one) { long long d01[30]; zero_one_bfs(&g, src, d01); for (int v = 0; v < n; v++) CHECK(d01[v] == fw[src][v], "zero_one_bfs"); }
        int bd[30]; bfs(&g, src, bd, NULL);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) fw[i][j] = i == j ? 0 : (LONG_LONG_INFINITY);
        for (int i = 0; i < mm; i++) { fw[es[i].u][es[i].v] = es[i].u == es[i].v ? 0 : 1; if (!directed && es[i].u != es[i].v) fw[es[i].v][es[i].u] = 1; }
        for (int k = 0; k < n; k++) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
            if (fw[i][k] < LONG_LONG_INFINITY && fw[k][j] < LONG_LONG_INFINITY && fw[i][k] + fw[k][j] < fw[i][j]) fw[i][j] = fw[i][k] + fw[k][j];
        for (int v = 0; v < n; v++) CHECK(bd[v] == (fw[src][v] == LONG_LONG_INFINITY ? -1 : fw[src][v]), "bfs");
        if (directed) {
            int order[30]; int c = topological_sort(&g, order);
            bool acyclic = true; for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j && fw[i][j] < LONG_LONG_INFINITY && fw[j][i] < LONG_LONG_INFINITY) acyclic = false;
            for (int i = 0; i < mm; i++) if (es[i].u == es[i].v) acyclic = false;
            CHECK((c == n) == acyclic, "topo cyc");
            if (c == n) { int at[30]; for (int i = 0; i < n; i++) at[order[i]] = i; for (int i = 0; i < mm; i++) CHECK(at[es[i].u] < at[es[i].v], "topo order"); }
        }
        graph_free(&g); free(es);
    }
    /* tree */
    int n = 1000; Edge *es = NEW_ARRAY(Edge, n - 1);
    for (int i = 1; i < n; i++) es[i - 1] = make_edge(i, (int)random_range(0, i - 1), 1);
    Graph g; graph_build(&g, n, es, n - 1, false);
    int *par = NEW_ARRAY(int, n), *dep = NEW_ARRAY(int, n), *ord = NEW_ARRAY(int, n);
    tree_bfs(&g, 0, par, dep, ord);
    bool ok = par[0] == -1;
    for (int i = 1; i < n; i++) if (par[i] != es[i - 1].v || dep[i] != dep[par[i]] + 1) ok = false;
    CHECK(ok, "tree_bfs");
    graph_free(&g); free(es); free(par); free(dep); free(ord);
}

static void test_str(void) {
    char s[200], t[200];
    for (int it = 0; it < 2000; it++) {
        int n = (int)random_range(1, 60), m = (int)random_range(1, 5), alpha = (int)random_range(1, 3);
        for (int i = 0; i < n; i++) s[i] = (char)('a' + random_range(0, alpha - 1));
        for (int i = 0; i < m; i++) t[i] = (char)('a' + random_range(0, alpha - 1));
        s[n] = t[m] = 0;
        int pi[200], z[200];
        prefix_function(s, n, pi); z_function(s, n, z);
        for (int i = 0; i < n; i++) {
            int best = 0; for (int k = 1; k <= i; k++) if (memcmp(s, s + i - k + 1, (size_t)k) == 0) best = k;
            CHECK(pi[i] == best, "pi");
            int zz = 0; while (i + zz < n && s[zz] == s[i + zz]) zz++;
            CHECK(z[i] == zz, "z");
        }
        int pos[200]; int c = kmp_search(s, n, t, m, pos), c2 = 0;
        for (int i = 0; i + m <= n; i++) if (memcmp(s + i, t, (size_t)m) == 0) { CHECK(c2 < c && pos[c2] == i, "kmp pos"); c2++; }
        CHECK(c == c2, "kmp cnt");
        RollingHash hs, ht; rolling_hash_init(&hs, s, n); rolling_hash_init(&ht, t, m);
        for (int q = 0; q < 30; q++) {
            int l1 = (int)random_range(0, n - 1), l2 = (int)random_range(0, n - 1);
            int len = (int)random_range(0, n - (l1 > l2 ? l1 : l2));
            bool eq = memcmp(s + l1, s + l2, (size_t)len) == 0;
            CHECK((rolling_hash_get(&hs, l1, l1 + len) == rolling_hash_get(&hs, l2, l2 + len)) == eq, "rhash");
            int lcp = 0; while (l1 + lcp < n && l2 + lcp < n && s[l1 + lcp] == s[l2 + lcp]) lcp++;
            CHECK(rolling_hash_common_prefix(&hs, l1, &hs, l2) == lcp, "lcp");
        }
        if (m <= n) CHECK((rolling_hash_get(&hs, 0, m) == rolling_hash_get(&ht, 0, m)) == (memcmp(s, t, (size_t)m) == 0), "cross rhash");
        if (n >= 2) { int k = n / 2; CHECK(rolling_hash_concat(rolling_hash_get(&hs, 0, k), rolling_hash_get(&hs, k, n), &hs, n - k) == rolling_hash_get(&hs, 0, n), "concat"); }
        rolling_hash_free(&hs); rolling_hash_free(&ht);
    }
    for (int it = 0; it < 100000; it++) {   /* rolling_hash_multiply against 128-bit arithmetic */
        unsigned long long a = random_64bit() % ROLLING_HASH_MOD, b = random_64bit() % ROLLING_HASH_MOD;
#ifdef __SIZEOF_INT128__
        CHECK(rolling_hash_multiply(a, b) == (unsigned long long)((unsigned __int128)a * b % ROLLING_HASH_MOD), "rolling_hash_multiply");
#else
        (void)a; (void)b;
#endif
    }
}

int main(void) {
    test_sort();   fprintf(stderr, "sort ok\n");
    test_math();   fprintf(stderr, "math ok\n");
    test_dsu_bit(); fprintf(stderr, "dsu/bit ok\n");
    test_seg();    fprintf(stderr, "segtree/lazyseg ok\n");
    test_heap_vec_hash(); fprintf(stderr, "heap/vec/hashmap ok\n");
    test_graph();  fprintf(stderr, "graph ok\n");
    test_str();    fprintf(stderr, "str ok\n");
    /* quick I/O check */
    print_long_long(LLONG_MIN); print_char(' '); print_long_long(LLONG_MAX); print_char(' '); print_line(0);
    flush_output();
    fprintf(stderr, fails ? "\n%d FAILURES\n" : "\nALL PASSED\n", fails);
    return fails != 0;
}
