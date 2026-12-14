/* Problem type: assignment problem (min-cost flow)
 * Input: N, then an N x N matrix: cost[i][j] = cost of giving job j to worker i
 * Output: the minimum total cost, then for each worker the job it gets (0-indexed) */
#include "../lib/base.h"
#include "../lib/mcf.h"

int main(void) {
    int n = read_int();
    int s = 2 * n, t = 2 * n + 1;
    MinCostFlow f; mcf_init(&f, 2 * n + 2);
    int *id = ALLOC(int, n * n);
    for (int i = 0; i < n; i++) mcf_add_edge(&f, s, i, 1, 0);
    for (int j = 0; j < n; j++) mcf_add_edge(&f, n + j, t, 1, 0);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) { ll c = read_ll(); id[i * n + j] = mcf_add_edge(&f, i, n + j, 1, c); }
    ll cost;
    mcf_flow(&f, s, t, n, &cost);
    wl(cost);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) if (mcf_edge_flow(&f, id[i * n + j])) { write_ll(j); write_char(i + 1 == n ? '\n' : ' '); }
    flush_out();
    return 0;
}
