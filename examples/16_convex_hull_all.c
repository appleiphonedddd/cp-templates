/* Problem type: convex hull including collinear boundary points (CSES "Convex Hull")
 * Input: n, then n points "x y"
 * Output: the number of points on the hull boundary, then those points (any order)
 * convex_hull() would drop points in the middle of an edge; this problem wants them. */
#include "../lib/base.h"
#include "../lib/geometry.h"

int main(void) {
    int n = read_int();
    Point *p = NEW_ARRAY(Point, n), *h = NEW_ARRAY(Point, n + 1);
    for (int i = 0; i < n; i++) { long long x = read_long_long(); long long y = read_long_long(); p[i] = make_point(x, y); }
    int k = convex_hull_all(p, n, h);
    print_line(k);
    for (int i = 0; i < k; i++) { print_with_space(h[i].x); print_line(h[i].y); }
    flush_output();
    return 0;
}
