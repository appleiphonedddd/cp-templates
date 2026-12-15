/* Problem type: shortest path in a grid maze (AtCoder ABC007 C style)
 * Input: R C / sy sx / gy gx (1-indexed) / R map rows ('#' wall, '.' floor)
 * Grid problems rarely need an explicit graph: BFS on the grid, with id = y * C + x */
#include "../lib/base.h"
#include "../lib/graph.h"   /* only for DELTA_X4 / DELTA_Y4 */

int main(void) {
    int R = read_int(), C = read_int();
    int sy = read_int() - 1, sx = read_int() - 1, gy = read_int() - 1, gx = read_int() - 1;
    char *grid = NEW_ARRAY(char, R * C);
    for (int y = 0; y < R; y++) for (int x = 0; x < C; x++) grid[y * C + x] = read_char();

    int *dist = NEW_ARRAY(int, R * C), *q = NEW_ARRAY(int, R * C);
    for (int i = 0; i < R * C; i++) dist[i] = -1;
    int head = 0, tail = 0;
    dist[sy * C + sx] = 0; q[tail++] = sy * C + sx;
    while (head < tail) {
        int cur = q[head++], y = cur / C, x = cur % C;
        for (int d = 0; d < 4; d++) {
            int ny = y + DELTA_Y4[d], nx = x + DELTA_X4[d];
            if (ny < 0 || ny >= R || nx < 0 || nx >= C) continue;
            int id = ny * C + nx;
            if (grid[id] == '#' || dist[id] != -1) continue;
            dist[id] = dist[cur] + 1;
            q[tail++] = id;
        }
    }
    print_line(dist[gy * C + gx]);
    flush_output();
    return 0;
}
