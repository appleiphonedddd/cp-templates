/* ============================================================
 * geometry.h — exact integer 2D geometry
 *
 *   Point p = make_point(x, y);  point_add / point_subtract;  cross(a, b);  dot(a, b);  distance_squared(a, b)
 *   orientation(a, b, c)            //  1 = left turn (counter-clockwise), -1 = right turn, 0 = collinear
 *   on_segment(p, a, b)     // p lies on segment ab (endpoints included)
 *   segments_intersect(a, b, c, d)   // segments ab and cd share at least one point
 *   polygon_area_doubled(p, n)     // TWICE the signed area (positive if counter-clockwise)
 *   point_in_polygon(q, p, n)   // 1 inside, 0 on the boundary, -1 outside
 *   convex_hull(p, n, out)      // strict hull: corners only, CCW; returns its size
 *   convex_hull_all(p, n, out)  // every input point ON the hull boundary (collinear ones too), CCW
 *     Problems that ask for "all points on the boundary" (e.g. CSES Convex Hull) need
 *     convex_hull_all; most others want the strict version.
 *   qsort(p, n, sizeof(Point), compare_angle)   // sort by angle around the origin, [-pi, pi)
 *
 * Overflow: cross products need |coordinates| <= ~1e9 to fit in long long.
 * For real-valued geometry, copy this file with double and an EPS.
 * ============================================================ */
#ifndef CP_GEOMETRY_H
#define CP_GEOMETRY_H
#include "base.h"

typedef struct { long long x, y; } Point;

static inline Point make_point(long long x, long long y) { Point p; p.x = x; p.y = y; return p; }
static inline Point point_add(Point a, Point b) { return make_point(a.x + b.x, a.y + b.y); }
static inline Point point_subtract(Point a, Point b) { return make_point(a.x - b.x, a.y - b.y); }
static inline bool point_equal(Point a, Point b) { return a.x == b.x && a.y == b.y; }
static inline long long cross(Point a, Point b) { return a.x * b.y - a.y * b.x; }
static inline long long dot(Point a, Point b) { return a.x * b.x + a.y * b.y; }
static inline long long cross_at(Point o, Point a, Point b) { return cross(point_subtract(a, o), point_subtract(b, o)); }
static inline long long distance_squared(Point a, Point b) { Point d = point_subtract(a, b); return dot(d, d); }
static inline int orientation(Point a, Point b, Point c) { long long v = cross_at(a, b, c); return (v > 0) - (v < 0); }

static inline bool on_segment(Point p, Point a, Point b) {
    return orientation(a, b, p) == 0 && minimum(a.x, b.x) <= p.x && p.x <= maximum(a.x, b.x)
                             && minimum(a.y, b.y) <= p.y && p.y <= maximum(a.y, b.y);
}
static inline bool segments_intersect(Point a, Point b, Point c, Point d) {
    int d1 = orientation(a, b, c), d2 = orientation(a, b, d), d3 = orientation(c, d, a), d4 = orientation(c, d, b);
    if (d1 * d2 < 0 && d3 * d4 < 0) return true;
    return on_segment(c, a, b) || on_segment(d, a, b) || on_segment(a, c, d) || on_segment(b, c, d);
}
static inline long long polygon_area_doubled(const Point *p, int n) {
    long long s = 0;
    for (int i = 0; i < n; i++) s += cross(p[i], p[(i + 1) % n]);
    return s;
}
static inline int point_in_polygon(Point q, const Point *p, int n) {
    bool in = false;
    for (int i = 0; i < n; i++) {
        Point a = p[i], b = p[(i + 1) % n];
        if (on_segment(q, a, b)) return 0;
        if (a.y > b.y) { Point t = a; a = b; b = t; }
        if (a.y <= q.y && q.y < b.y && cross_at(a, b, q) > 0) in = !in;   /* crossing to the right */
    }
    return in ? 1 : -1;
}

static inline int compare_point_xy(const void *a, const void *b) {
    const Point *p = (const Point *)a, *q = (const Point *)b;
    if (p->x != q->x) return (p->x > q->x) - (p->x < q->x);
    return (p->y > q->y) - (p->y < q->y);
}
/* Andrew's monotone chain. out needs room for n + 1 points. p is reordered (sorted). */
static inline int convex_hull(Point *p, int n, Point *out) {
    qsort(p, (size_t)n, sizeof(Point), compare_point_xy);
    int m = 0;
    for (int i = 0; i < n; i++) if (m == 0 || !point_equal(p[i], p[m - 1])) p[m++] = p[i];   /* dedupe */
    n = m;
    if (n <= 2) { for (int i = 0; i < n; i++) out[i] = p[i]; return n; }
    int k = 0;
    for (int i = 0; i < n; i++) {                       /* lower hull */
        while (k >= 2 && cross_at(out[k - 2], out[k - 1], p[i]) <= 0) k--;
        out[k++] = p[i];
    }
    for (int i = n - 2, lo = k + 1; i >= 0; i--) {      /* upper hull */
        while (k >= lo && cross_at(out[k - 2], out[k - 1], p[i]) <= 0) k--;
        out[k++] = p[i];
    }
    return k - 1;   /* last point equals the first */
}

/* Graham scan that keeps collinear boundary points. Duplicates are removed.
 * Starts at the lowest (then leftmost) point, goes counter-clockwise.
 * If all points are collinear, returns them in order along the line. */
static Point cp_hull_p0_;
static inline int cmp_hull_angle_(const void *a, const void *b) {
    Point p = *(const Point *)a, q = *(const Point *)b;
    long long c = cross_at(cp_hull_p0_, p, q);
    if (c != 0) return c > 0 ? -1 : 1;                    /* p first if q is counter-clockwise of p */
    long long dp = distance_squared(cp_hull_p0_, p), dq = distance_squared(cp_hull_p0_, q);
    return (dp > dq) - (dp < dq);                         /* same direction: nearer first */
}
static inline int convex_hull_all(Point *p, int n, Point *out) {
    qsort(p, (size_t)n, sizeof(Point), compare_point_xy);
    int m = 0;
    for (int i = 0; i < n; i++) if (m == 0 || !point_equal(p[i], p[m - 1])) p[m++] = p[i];
    n = m;
    if (n <= 2) { for (int i = 0; i < n; i++) out[i] = p[i]; return n; }
    int lo = 0;
    for (int i = 1; i < n; i++) if (p[i].y < p[lo].y || (p[i].y == p[lo].y && p[i].x < p[lo].x)) lo = i;
    Point t = p[0]; p[0] = p[lo]; p[lo] = t;
    cp_hull_p0_ = p[0];
    qsort(p + 1, (size_t)(n - 1), sizeof(Point), cmp_hull_angle_);
    int i = n - 1;                                        /* last ray from p0: farthest first */
    while (i > 0 && cross_at(p[0], p[i], p[n - 1]) == 0) i--;
    if (i == 0) { for (int j = 0; j < n; j++) out[j] = p[j]; return n; }   /* all collinear */
    for (int a = i + 1, b = n - 1; a < b; a++, b--) { Point x = p[a]; p[a] = p[b]; p[b] = x; }
    int k = 0;
    for (int j = 0; j < n; j++) {
        while (k >= 2 && cross_at(out[k - 2], out[k - 1], p[j]) < 0) k--;   /* pop right turns only */
        out[k++] = p[j];
    }
    return k;
}

/* angle sort around the origin, counter-clockwise starting from the negative x-axis,
 * i.e. angles in [-pi, pi); (0,0) sorts first; equal angles compare equal */
static inline int pt_half_(Point p) { return (p.y < 0 || (p.y == 0 && p.x < 0)) ? 0 : 1; }
static inline int compare_angle(const void *a, const void *b) {
    Point p = *(const Point *)a, q = *(const Point *)b;
    bool pz = p.x == 0 && p.y == 0, qz = q.x == 0 && q.y == 0;
    if (pz || qz) return (int)qz - (int)pz;
    int hp = pt_half_(p), hq = pt_half_(q);
    if (hp != hq) return hp - hq;
    long long c = cross(p, q);
    return (c < 0) - (c > 0);
}

#endif /* CP_GEOMETRY_H */
