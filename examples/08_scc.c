/* Problem type: strongly connected components (Library Checker "Strongly Connected Components")
 * Input: N M, then M directed edges "a b"
 * Output: the number of components K, then each component as "size v1 v2 ...",
 *         components listed in topological order */
#include "../lib/base.h"
#include "../lib/graph.h"
#include "../lib/scc.h"

int main(void) {
    int n = read_int(), m = read_int();
    Edge *es = ALLOC(Edge, m);
    for (int i = 0; i < m; i++) { int a = read_int(), b = read_int(); es[i] = make_edge(a, b, 0); }
    Graph g; graph_build(&g, n, es, m, true);
    int *comp = ALLOC(int, n);
    int k = scc(&g, comp);

    /* bucket vertices by component (counting sort) */
    int *cnt = ALLOC(int, k + 1), *pos = ALLOC(int, k + 1), *list = ALLOC(int, n);
    for (int v = 0; v < n; v++) cnt[comp[v] + 1]++;
    for (int c = 0; c < k; c++) cnt[c + 1] += cnt[c];
    for (int c = 0; c <= k; c++) pos[c] = cnt[c];
    for (int v = 0; v < n; v++) list[pos[comp[v]]++] = v;

    wl(k);
    for (int c = 0; c < k; c++) {
        write_ll(cnt[c + 1] - cnt[c]);
        for (int i = cnt[c]; i < cnt[c + 1]; i++) { write_char(' '); write_ll(list[i]); }
        write_char('\n');
    }
    flush_out();
    return 0;
}
