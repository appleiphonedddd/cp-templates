/* Problem type: assignment problem (min-cost flow)
 * Input: N, then an N x N matrix: cost[i][j] = cost of giving job j to worker i
 * Output: the minimum total cost, then for each worker the job it gets (0-indexed) */
#include "../lib/base.h"
#include "../lib/min_cost_flow.h"

int main(void) {
    int n = read_int();
    int s = 2 * n, t = 2 * n + 1;
    MinCostFlow f; min_cost_flow_init(&f, 2 * n + 2);
    int *id = NEW_ARRAY(int, n * n);
    for (int i = 0; i < n; i++) min_cost_flow_add_edge(&f, s, i, 1, 0);
    for (int j = 0; j < n; j++) min_cost_flow_add_edge(&f, n + j, t, 1, 0);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) { long long c = read_long_long(); id[i * n + j] = min_cost_flow_add_edge(&f, i, n + j, 1, c); }
    long long cost;
    min_cost_flow_solve(&f, s, t, n, &cost);
    print_line(cost);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) if (min_cost_flow_edge_flow(&f, id[i * n + j])) { print_long_long(j); print_char(i + 1 == n ? '\n' : ' '); }
    flush_output();
    return 0;
}
