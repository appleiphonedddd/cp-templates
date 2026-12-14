/* Problem type: convex hull including collinear boundary points (CSES "Convex Hull")
 * Input: n, then n points "x y"
 * Output: the number of points on the hull boundary, then those points (any order)
 * convex_hull() would drop points in the middle of an edge; this problem wants them. */
#include "../lib/base.h"
#include "../lib/geometry.h"

int main(void) {
    int n = read_int();
    Pt *p = ALLOC(Pt, n), *h = ALLOC(Pt, n + 1);
    for (int i = 0; i < n; i++) { ll x = read_ll(); ll y = read_ll(); p[i] = pt(x, y); }
    int k = convex_hull_all(p, n, h);
    wl(k);
    for (int i = 0; i < k; i++) { ws(h[i].x); wl(h[i].y); }
    flush_out();
    return 0;
}
