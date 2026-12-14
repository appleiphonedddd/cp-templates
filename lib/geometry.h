/* ============================================================
 * geometry.h — exact integer 2D geometry
 *
 *   Pt p = pt(x, y);  pt_add / pt_sub;  cross(a, b);  dot(a, b);  dist2(a, b)
 *   ccw(a, b, c)            //  1 = left turn (counter-clockwise), -1 = right turn, 0 = collinear
 *   on_segment(p, a, b)     // p lies on segment ab (endpoints included)
 *   seg_intersect(a, b, c, d)   // segments ab and cd share at least one point
 *   polygon_area2(p, n)     // TWICE the signed area (positive if counter-clockwise)
 *   point_in_polygon(q, p, n)   // 1 inside, 0 on the boundary, -1 outside
 *   convex_hull(p, n, out)  // strict hull (no collinear points), CCW; returns its size
 *   qsort(p, n, sizeof(Pt), cmp_arg)   // sort by angle around the origin, [-pi, pi)
 *
 * Overflow: cross products need |coordinates| <= ~1e9 to fit in ll.
 * For real-valued geometry, copy this file with double and an EPS.
 * ============================================================ */
#ifndef CP_GEOMETRY_H
#define CP_GEOMETRY_H
#include "base.h"

typedef struct { ll x, y; } Pt;

static inline Pt pt(ll x, ll y) { Pt p; p.x = x; p.y = y; return p; }
static inline Pt pt_add(Pt a, Pt b) { return pt(a.x + b.x, a.y + b.y); }
static inline Pt pt_sub(Pt a, Pt b) { return pt(a.x - b.x, a.y - b.y); }
static inline bool pt_eq(Pt a, Pt b) { return a.x == b.x && a.y == b.y; }
static inline ll cross(Pt a, Pt b) { return a.x * b.y - a.y * b.x; }
static inline ll dot(Pt a, Pt b) { return a.x * b.x + a.y * b.y; }
static inline ll cross3(Pt o, Pt a, Pt b) { return cross(pt_sub(a, o), pt_sub(b, o)); }
static inline ll dist2(Pt a, Pt b) { Pt d = pt_sub(a, b); return dot(d, d); }
static inline int ccw(Pt a, Pt b, Pt c) { ll v = cross3(a, b, c); return (v > 0) - (v < 0); }

static inline bool on_segment(Pt p, Pt a, Pt b) {
    return ccw(a, b, p) == 0 && min_ll(a.x, b.x) <= p.x && p.x <= max_ll(a.x, b.x)
                             && min_ll(a.y, b.y) <= p.y && p.y <= max_ll(a.y, b.y);
}
static inline bool seg_intersect(Pt a, Pt b, Pt c, Pt d) {
    int d1 = ccw(a, b, c), d2 = ccw(a, b, d), d3 = ccw(c, d, a), d4 = ccw(c, d, b);
    if (d1 * d2 < 0 && d3 * d4 < 0) return true;
    return on_segment(c, a, b) || on_segment(d, a, b) || on_segment(a, c, d) || on_segment(b, c, d);
}
static inline ll polygon_area2(const Pt *p, int n) {
    ll s = 0;
    for (int i = 0; i < n; i++) s += cross(p[i], p[(i + 1) % n]);
    return s;
}
static inline int point_in_polygon(Pt q, const Pt *p, int n) {
    bool in = false;
    for (int i = 0; i < n; i++) {
        Pt a = p[i], b = p[(i + 1) % n];
        if (on_segment(q, a, b)) return 0;
        if (a.y > b.y) { Pt t = a; a = b; b = t; }
        if (a.y <= q.y && q.y < b.y && cross3(a, b, q) > 0) in = !in;   /* crossing to the right */
    }
    return in ? 1 : -1;
}

static inline int cmp_pt_xy(const void *a, const void *b) {
    const Pt *p = (const Pt *)a, *q = (const Pt *)b;
    if (p->x != q->x) return (p->x > q->x) - (p->x < q->x);
    return (p->y > q->y) - (p->y < q->y);
}
/* Andrew's monotone chain. out needs room for n + 1 points. p is reordered (sorted). */
static inline int convex_hull(Pt *p, int n, Pt *out) {
    qsort(p, (size_t)n, sizeof(Pt), cmp_pt_xy);
    int m = 0;
    for (int i = 0; i < n; i++) if (m == 0 || !pt_eq(p[i], p[m - 1])) p[m++] = p[i];   /* dedupe */
    n = m;
    if (n <= 2) { for (int i = 0; i < n; i++) out[i] = p[i]; return n; }
    int k = 0;
    for (int i = 0; i < n; i++) {                       /* lower hull */
        while (k >= 2 && cross3(out[k - 2], out[k - 1], p[i]) <= 0) k--;
        out[k++] = p[i];
    }
    for (int i = n - 2, lo = k + 1; i >= 0; i--) {      /* upper hull */
        while (k >= lo && cross3(out[k - 2], out[k - 1], p[i]) <= 0) k--;
        out[k++] = p[i];
    }
    return k - 1;   /* last point equals the first */
}

/* angle sort around the origin, counter-clockwise starting from the negative x-axis,
 * i.e. angles in [-pi, pi); (0,0) sorts first; equal angles compare equal */
static inline int pt_half_(Pt p) { return (p.y < 0 || (p.y == 0 && p.x < 0)) ? 0 : 1; }
static inline int cmp_arg(const void *a, const void *b) {
    Pt p = *(const Pt *)a, q = *(const Pt *)b;
    bool pz = p.x == 0 && p.y == 0, qz = q.x == 0 && q.y == 0;
    if (pz || qz) return (int)qz - (int)pz;
    int hp = pt_half_(p), hq = pt_half_(q);
    if (hp != hq) return hp - hq;
    ll c = cross(p, q);
    return (c < 0) - (c > 0);
}

#endif /* CP_GEOMETRY_H */
