/* Problem type: lowest common ancestor queries (Library Checker "Lowest Common Ancestor")
 * Input: N Q, then p_1 .. p_{N-1} (parent of vertex i, root is 0), then Q lines "u v"
 * Output: LCA(u, v) for each query */
#include "../lib/base.h"
#include "../lib/graph.h"
#include "../lib/lca.h"

int main(void) {
    int n = read_int(), q = read_int();
    Edge *es = NEW_ARRAY(Edge, n);
    for (int i = 1; i < n; i++) es[i - 1] = make_edge(read_int(), i, 1);
    Graph g; graph_build(&g, n, es, n - 1, false);
    LCA L; lca_init(&L, &g, 0);
    while (q--) {
        int u = read_int(), v = read_int();
        print_line(lca(&L, u, v));
    }
    flush_output();
    return 0;
}
