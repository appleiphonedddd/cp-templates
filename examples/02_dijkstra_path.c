/* Problem type: single-source shortest path + path restoration (Library Checker "Shortest Path")
 * Input: N M s t, then M lines "a b c" (directed edge a->b with weight c)
 * Output: -1 if unreachable; otherwise "distance edge_count", then each edge of the path on its own line */
#include "../lib/base.h"
#include "../lib/graph.h"

int main(void) {
    int n = read_int(), m = read_int(), s = read_int(), t = read_int();
    Edge *es = ALLOC(Edge, m);
    for (int i = 0; i < m; i++) {
        int a = read_int(), b = read_int();
        es[i] = make_edge(a, b, read_ll());
    }
    Graph g; graph_build(&g, n, es, m, true);
    ll *dist = ALLOC(ll, n);
    int *prev = ALLOC(int, n), *path = ALLOC(int, n);
    dijkstra(&g, s, dist, prev);
    if (dist[t] == INF_LL) { wl(-1); flush_out(); return 0; }
    int len = restore_path(prev, s, t, path);
    ws(dist[t]); wl(len - 1);
    for (int i = 0; i + 1 < len; i++) { ws(path[i]); wl(path[i + 1]); }
    flush_out();
    return 0;
}
