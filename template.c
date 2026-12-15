/* ============================================================
 * Main competitive programming template (C11)
 *   - Uncomment the #include lines for the modules you need
 *   - Local: gcc -std=c11 -O2 -Wall -DLOCAL main.c -o main -lm
 *     (-DLOCAL turns on debug_print() and the library's index / range checks)
 *   - At most ONE read_* call per function call: make_edge(read_int(), read_int(), 0)
 *     may read the two values in either order. Read into variables first.
 *   - Before submitting: python3 bundle.py main.c -o submit.c   (merges into one file)
 * ============================================================ */
#include "lib/base.h"
// --- containers & basics ---
// #include "lib/vector.h"                  // dynamic array VecInt / VecLongLong / DEFINE_VECTOR
// #include "lib/heap.h"                    // priority queue DEFINE_HEAP
// #include "lib/hashmap.h"                 // long long -> long long hash map
// #include "lib/sort.h"                    // radix sort, lower_bound, dedup, compression, binary search on answer
// --- range queries ---
// #include "lib/fenwick_tree.h"            // Fenwick tree (binary indexed tree)
// #include "lib/segment_tree.h"            // generic segment tree
// #include "lib/lazy_segment_tree.h"       // generic lazy segment tree
// #include "lib/sparse_table.h"            // O(1) static range min / max / gcd
// #include "lib/wavelet_matrix.h"          // static k-th smallest / count in range (wavelet matrix)
// #include "lib/persistent_segment_tree.h" // persistent segment tree (versions, online range k-th)
// #include "lib/mo_algorithm.h"            // Mo's algorithm (offline range queries)
// --- graphs & trees ---
// #include "lib/union_find.h"              // union-find
// #include "lib/graph.h"                   // CSR graph, read_edges, BFS, Dijkstra, 0-1 BFS, Bellman-Ford, topological sort
// #include "lib/tree.h"                    // tree distances, diameter
// #include "lib/lca.h"                     // LCA by binary lifting, k-th ancestor
// #include "lib/hld.h"                     // heavy-light decomposition: path / subtree queries
// #include "lib/scc.h"                     // strongly connected components, 2-SAT
// #include "lib/max_flow.h"                // max flow (Dinic), min cut
// #include "lib/min_cost_flow.h"           // min-cost flow
// #include "lib/bipartite_matching.h"      // bipartite matching (Hopcroft-Karp)
// --- math ---
// #include "lib/number_theory.h"           // gcd, pow, inverse, binomial, sieves, pi(n), Miller-Rabin, floor_sum
// #include "lib/matrix.h"                  // matrix power
// #include "lib/linear_recurrence.h"       // linear recurrences: Kitamasa, Bostan-Mori, Berlekamp-Massey
// #include "lib/convolution.h"             // convolution: mod 998244353, any mod, exact integers
// #include "lib/geometry.h"                // exact integer geometry, convex hull
// #include "lib/geometry_real.h"           // floating-point geometry: distances, intersections, circles
// --- strings ---
// #include "lib/string_algorithms.h"       // KMP, Z, Manacher, rolling hash
// #include "lib/trie.h"                    // trie, compact trie, binary (xor) trie
// #include "lib/aho_corasick.h"            // multi-pattern matching
// #include "lib/suffix_array.h"            // suffix array + LCP

#define MULTI_TEST 0   /* set to 1 when the first line is the number of test cases */

static void solve(void) {
    int n = read_int();
    long long *a = PER_TEST_ARRAY(long long, n);   /* zero-filled, released automatically after solve() */
    read_array_long_long(a, n);

    long long sum = 0;
    for (int i = 0; i < n; i++) sum += a[i];
    print_line(sum);
}

int main(void) {
    int test_count = MULTI_TEST ? read_int() : 1;
    for (int test = 0; test < test_count; test++) {
        solve();
        arena_reset();   /* frees every PER_TEST_ARRAY() array of this test case */
    }
    flush_output();
    return 0;
}
