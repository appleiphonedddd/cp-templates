/* ============================================================
 * Main competitive programming template (C11)
 *   - Uncomment the #include lines for the modules you need
 *   - Local: gcc -std=c11 -O2 -Wall -DLOCAL main.c -o main -lm
 *     (-DLOCAL turns on dbg() and the library's index / range checks)
 *   - At most ONE read_* call per function call: make_edge(read_int(), read_int(), 0)
 *     may read the two values in either order. Read into variables first.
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
// #include "lib/wavelet.h"       // static k-th smallest / count in range (wavelet matrix)
// #include "lib/pseg.h"          // persistent segment tree (versions, online range k-th)
// #include "lib/mo.h"            // Mo's algorithm (offline range queries)
// --- graphs & trees ---
// #include "lib/dsu.h"           // union-find
// #include "lib/graph.h"         // CSR graph, read_edges, BFS, Dijkstra, 0-1 BFS, Bellman-Ford, topo sort
// #include "lib/tree.h"          // tree distances, diameter
// #include "lib/lca.h"           // LCA by binary lifting, k-th ancestor
// #include "lib/hld.h"           // heavy-light decomposition: path / subtree queries
// #include "lib/scc.h"           // strongly connected components, 2-SAT
// #include "lib/maxflow.h"       // max flow (Dinic), min cut
// #include "lib/mcf.h"           // min-cost flow
// #include "lib/bipartite.h"     // bipartite matching (Hopcroft-Karp)
// --- math ---
// #include "lib/math.h"          // gcd, pow, inverse, nCr, sieves, pi(n), Miller-Rabin, floor_sum
// #include "lib/matrix.h"        // matrix power
// #include "lib/kitamasa.h"      // linear recurrences: Kitamasa, Bostan-Mori, Berlekamp-Massey
// #include "lib/ntt.h"           // convolution: mod 998244353, any mod, exact integers
// #include "lib/geometry.h"      // exact integer geometry, convex hull
// #include "lib/geometry_f.h"    // floating-point geometry: distances, intersections, circles
// --- strings ---
// #include "lib/str.h"           // KMP, Z, Manacher, rolling hash
// #include "lib/trie.h"          // trie, compact trie, binary (xor) trie
// #include "lib/aho_corasick.h"  // multi-pattern matching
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
