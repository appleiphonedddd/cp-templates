/* Problem type: single-source shortest path + path restoration (Library Checker "Shortest Path")
 * Input: N M s t, then M lines "a b c" (directed edge a->b with weight c)
 * Output: -1 if unreachable; otherwise "distance edge_count", then each edge of the path on its own line */
#include "../lib/base.h"
#include "../lib/graph.h"

int main(void) {
    int n = read_int(), m = read_int(), s = read_int(), t = read_int();
    Edge *es = NEW_ARRAY(Edge, m);
    for (int i = 0; i < m; i++) {
        int a = read_int(), b = read_int();
        es[i] = make_edge(a, b, read_long_long());
    }
    Graph g; graph_build(&g, n, es, m, true);
    long long *dist = NEW_ARRAY(long long, n);
    int *prev = NEW_ARRAY(int, n), *path = NEW_ARRAY(int, n);
    dijkstra(&g, s, dist, prev);
    if (dist[t] == LONG_LONG_INFINITY) { print_line(-1); flush_output(); return 0; }
    int len = restore_path(prev, s, t, path);
    print_with_space(dist[t]); print_line(len - 1);
    for (int i = 0; i + 1 < len; i++) { print_with_space(path[i]); print_line(path[i + 1]); }
    flush_output();
    return 0;
}
