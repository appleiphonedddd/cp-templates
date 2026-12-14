/* ============================================================
 * Main competitive programming template (C11)
 *   - Uncomment the #include lines for the modules you need
 *   - Local: gcc -std=c11 -O2 -Wall -DLOCAL main.c -o main -lm
 *   - Before submitting: python3 bundle.py main.c -o submit.c   (merges into one file)
 * ============================================================ */
#include "lib/base.h"
// --- containers & basics ---
// #include "lib/vec.h"           // dynamic array VecInt / VecLL / DEFINE_VEC
// #include "lib/heap.h"          // priority queue DEFINE_HEAP
// #include "lib/hashmap.h"       // ll -> ll hash map
// #include "lib/sort.h"          // radix sort, lower_bound, dedup, compression, binary search on answer
// --- range queries ---
// #include "lib/fenwick.h"       // Fenwick tree (BIT)
// #include "lib/segtree.h"       // generic segment tree
// #include "lib/lazyseg.h"       // generic lazy segment tree
// #include "lib/sparse_table.h"  // O(1) static range min / max / gcd
// #include "lib/mo.h"            // Mo's algorithm (offline range queries)
// --- graphs & trees ---
// #include "lib/dsu.h"           // union-find
// #include "lib/graph.h"         // CSR graph, BFS, Dijkstra, 0-1 BFS, Bellman-Ford, topo sort
// #include "lib/tree.h"          // LCA, binary lifting, k-th ancestor, diameter
// #include "lib/scc.h"           // strongly connected components, 2-SAT
// #include "lib/maxflow.h"       // max flow (Dinic), min cut
// #include "lib/bipartite.h"     // bipartite matching (Hopcroft-Karp)
// --- math ---
// #include "lib/math.h"          // gcd, pow, inverse, nCr, sieve, Miller-Rabin
// #include "lib/matrix.h"        // matrix power (linear recurrences)
// #include "lib/ntt.h"           // NTT convolution mod 998244353
// #include "lib/geometry.h"      // cross product, segment intersection, convex hull
// --- strings ---
// #include "lib/str.h"           // KMP, Z, Manacher, rolling hash
// #include "lib/trie.h"          // trie, binary (xor) trie
// #include "lib/suffix_array.h"  // suffix array + LCP

#define MULTI_TEST 0   /* set to 1 when the first line is the number of test cases T */

static void solve(void) {
    int n = read_int();
    ll *a = NEW(ll, n);          /* NEW: zero-filled array, released automatically after solve() */
    read_arr_ll(a, n);

    ll sum = 0;
    REP(i, n) sum += a[i];
    wl(sum);
}

int main(void) {
    int T = MULTI_TEST ? read_int() : 1;
    while (T--) {
        solve();
        arena_reset();           /* frees every NEW() array of this test case */
    }
    flush_out();
    return 0;
}
