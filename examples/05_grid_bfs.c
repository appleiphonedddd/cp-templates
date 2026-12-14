/* Problem type: shortest path in a grid maze (AtCoder ABC007 C style)
 * Input: R C / sy sx / gy gx (1-indexed) / R map rows ('#' wall, '.' floor)
 * Grid problems rarely need an explicit graph: BFS on the grid, with id = y * C + x */
#include "../lib/base.h"
#include "../lib/graph.h"   /* only for DX4 / DY4 */

int main(void) {
    int R = read_int(), C = read_int();
    int sy = read_int() - 1, sx = read_int() - 1, gy = read_int() - 1, gx = read_int() - 1;
    char *grid = ALLOC(char, R * C);
    for (int y = 0; y < R; y++) for (int x = 0; x < C; x++) grid[y * C + x] = read_char();

    int *dist = ALLOC(int, R * C), *q = ALLOC(int, R * C);
    for (int i = 0; i < R * C; i++) dist[i] = -1;
    int head = 0, tail = 0;
    dist[sy * C + sx] = 0; q[tail++] = sy * C + sx;
    while (head < tail) {
        int cur = q[head++], y = cur / C, x = cur % C;
        for (int d = 0; d < 4; d++) {
            int ny = y + DY4[d], nx = x + DX4[d];
            if (ny < 0 || ny >= R || nx < 0 || nx >= C) continue;
            int id = ny * C + nx;
            if (grid[id] == '#' || dist[id] != -1) continue;
            dist[id] = dist[cur] + 1;
            q[tail++] = id;
        }
    }
    wl(dist[gy * C + gx]);
    flush_out();
    return 0;
}
