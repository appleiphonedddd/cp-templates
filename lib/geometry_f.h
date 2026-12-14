/* ============================================================
 * geometry_f.h — floating-point 2D geometry (double, with an epsilon)
 *
 * Use geometry.h (exact integers) whenever inputs are integers and you only
 * need orientation / hull / area. Use this file when the answer is a real
 * number or needs intersections: distances, projections, circles.
 *
 *   PtF p = ptf(x, y);  ptf_add / ptf_sub / ptf_mul;  dotf, crossf, normf (length), argf
 *   sgnf(x)                          // -1 / 0 / 1 with tolerance EPS_F
 *   projectf(p, a, b)                // projection of p onto line ab
 *   reflectf(p, a, b)                // mirror image of p across line ab
 *   line_intersectionf(a, b, c, d, &q)     // lines ab, cd; false if parallel
 *   dist_point_linef(p, a, b)  dist_point_segmentf(p, a, b)  dist_segmentsf(a, b, c, d)
 *   seg_intersectf(a, b, c, d)       // segments share a point (within EPS_F)
 *   polygon_areaf(p, n)              // signed area (positive if counter-clockwise)
 *   point_in_polygonf(q, p, n)       // 1 inside, 0 on the boundary, -1 outside
 *   circle_line_intersectionf(c, r, a, b, out)            // returns 0, 1 or 2 points
 *   circle_circle_intersectionf(c1, r1, c2, r2, out)      // 0, 1, 2 points; 3 = same circle
 *
 * EPS_F defaults to 1e-9; #define EPS_F before the include to change it
 * (scale it with your coordinates: 1e-9 suits |coordinates| <= ~1e4).
 * Print with write_double(x, 10) from base.h.
 * ============================================================ */
#ifndef CP_GEOMETRY_F_H
#define CP_GEOMETRY_F_H
#include "base.h"

#ifndef EPS_F
#define EPS_F 1e-9
#endif

typedef struct { double x, y; } PtF;

static inline PtF ptf(double x, double y) { PtF p; p.x = x; p.y = y; return p; }
static inline int sgnf(double x) { return (x > EPS_F) - (x < -EPS_F); }
static inline PtF ptf_add(PtF a, PtF b) { return ptf(a.x + b.x, a.y + b.y); }
static inline PtF ptf_sub(PtF a, PtF b) { return ptf(a.x - b.x, a.y - b.y); }
static inline PtF ptf_mul(PtF a, double k) { return ptf(a.x * k, a.y * k); }
static inline double dotf(PtF a, PtF b) { return a.x * b.x + a.y * b.y; }
static inline double crossf(PtF a, PtF b) { return a.x * b.y - a.y * b.x; }
static inline double cross3f(PtF o, PtF a, PtF b) { return crossf(ptf_sub(a, o), ptf_sub(b, o)); }
static inline double normf(PtF a) { return sqrt(dotf(a, a)); }
static inline double distf(PtF a, PtF b) { return normf(ptf_sub(a, b)); }
static inline double argf(PtF a) { return atan2(a.y, a.x); }
static inline PtF rotatef(PtF a, double t) { double c = cos(t), s = sin(t); return ptf(a.x * c - a.y * s, a.x * s + a.y * c); }
static inline bool ptf_eq(PtF a, PtF b) { return sgnf(a.x - b.x) == 0 && sgnf(a.y - b.y) == 0; }

static inline PtF projectf(PtF p, PtF a, PtF b) {
    PtF d = ptf_sub(b, a);
    return ptf_add(a, ptf_mul(d, dotf(ptf_sub(p, a), d) / dotf(d, d)));
}
static inline PtF reflectf(PtF p, PtF a, PtF b) {
    PtF q = projectf(p, a, b);
    return ptf_sub(ptf_mul(q, 2), p);
}
static inline bool line_intersectionf(PtF a, PtF b, PtF c, PtF d, PtF *q) {
    PtF r = ptf_sub(b, a), s = ptf_sub(d, c);
    double den = crossf(r, s);
    if (sgnf(den) == 0) return false;
    *q = ptf_add(a, ptf_mul(r, crossf(ptf_sub(c, a), s) / den));
    return true;
}
static inline double dist_point_linef(PtF p, PtF a, PtF b) { return fabs(cross3f(a, b, p)) / distf(a, b); }
static inline double dist_point_segmentf(PtF p, PtF a, PtF b) {
    PtF d = ptf_sub(b, a);
    double len2 = dotf(d, d);
    if (len2 == 0) return distf(p, a);
    double t = dotf(ptf_sub(p, a), d) / len2;
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    return distf(p, ptf_add(a, ptf_mul(d, t)));
}
static inline bool on_segmentf(PtF p, PtF a, PtF b) {
    return sgnf(cross3f(a, b, p)) == 0 && sgnf(dotf(ptf_sub(a, p), ptf_sub(b, p))) <= 0;
}
static inline bool seg_intersectf(PtF a, PtF b, PtF c, PtF d) {
    int d1 = sgnf(cross3f(a, b, c)), d2 = sgnf(cross3f(a, b, d));
    int d3 = sgnf(cross3f(c, d, a)), d4 = sgnf(cross3f(c, d, b));
    if (d1 * d2 < 0 && d3 * d4 < 0) return true;
    return on_segmentf(c, a, b) || on_segmentf(d, a, b) || on_segmentf(a, c, d) || on_segmentf(b, c, d);
}
static inline double dist_segmentsf(PtF a, PtF b, PtF c, PtF d) {
    if (seg_intersectf(a, b, c, d)) return 0;
    double r = dist_point_segmentf(a, c, d), t;
    if ((t = dist_point_segmentf(b, c, d)) < r) r = t;
    if ((t = dist_point_segmentf(c, a, b)) < r) r = t;
    if ((t = dist_point_segmentf(d, a, b)) < r) r = t;
    return r;
}
static inline double polygon_areaf(const PtF *p, int n) {
    double s = 0;
    for (int i = 0; i < n; i++) s += crossf(p[i], p[(i + 1) % n]);
    return s / 2;
}
static inline int point_in_polygonf(PtF q, const PtF *p, int n) {
    bool in = false;
    for (int i = 0; i < n; i++) {
        PtF a = p[i], b = p[(i + 1) % n];
        if (on_segmentf(q, a, b)) return 0;
        if (a.y > b.y) { PtF t = a; a = b; b = t; }
        if (a.y <= q.y && q.y < b.y && cross3f(a, b, q) > 0) in = !in;
    }
    return in ? 1 : -1;
}
static inline int circle_line_intersectionf(PtF c, double r, PtF a, PtF b, PtF *out) {
    PtF h = projectf(c, a, b);
    double d2 = dotf(ptf_sub(h, c), ptf_sub(h, c)), r2 = r * r;
    int s = sgnf(d2 - r2);
    if (s > 0) return 0;
    if (s == 0) { out[0] = h; return 1; }
    PtF dir = ptf_sub(b, a);
    double k = sqrt(r2 - d2) / normf(dir);
    out[0] = ptf_sub(h, ptf_mul(dir, k));
    out[1] = ptf_add(h, ptf_mul(dir, k));
    return 2;
}
static inline int circle_circle_intersectionf(PtF c1, double r1, PtF c2, double r2, PtF *out) {
    PtF dv = ptf_sub(c2, c1);
    double d = normf(dv);
    if (sgnf(d) == 0) return sgnf(r1 - r2) == 0 ? 3 : 0;          /* concentric */
    if (sgnf(d - (r1 + r2)) > 0 || sgnf(fabs(r1 - r2) - d) > 0) return 0;
    double a = (r1 * r1 - r2 * r2 + d * d) / (2 * d);             /* distance from c1 to the chord */
    double h2 = r1 * r1 - a * a;
    PtF m = ptf_add(c1, ptf_mul(dv, a / d));
    if (sgnf(d - (r1 + r2)) == 0 || sgnf(fabs(r1 - r2) - d) == 0 || h2 <= 0) { out[0] = m; return 1; }   /* tangent */
    double h = sqrt(h2);
    PtF perp = ptf(-dv.y / d, dv.x / d);
    out[0] = ptf_add(m, ptf_mul(perp, h));
    out[1] = ptf_sub(m, ptf_mul(perp, h));
    return 2;
}

#endif /* CP_GEOMETRY_F_H */
