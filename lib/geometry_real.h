/* ============================================================
 * geometry_real.h — floating-point 2D geometry (double, with an epsilon)
 *
 * Use geometry.h (exact integers) whenever inputs are integers and you only
 * need orientation / hull / area. Use this file when the answer is a real
 * number or needs intersections: distances, projections, circles.
 *
 *   RealPoint p = make_real_point(x, y);  real_point_add / real_point_subtract / real_point_scale;  dot_real, cross_real, length_real (length), angle_real
 *   sign_real(x)                          // -1 / 0 / 1 with tolerance REAL_EPSILON
 *   project_real(p, a, b)                // projection of p onto line ab
 *   reflect_real(p, a, b)                // mirror image of p across line ab
 *   line_intersection_real(a, b, c, d, &q)     // lines ab, cd; false if parallel
 *   distance_point_line_real(p, a, b)  distance_point_segment_real(p, a, b)  distance_segments_real(a, b, c, d)
 *   segments_intersect_real(a, b, c, d)       // segments share a point (within REAL_EPSILON)
 *   polygon_area_real(p, n)              // signed area (positive if counter-clockwise)
 *   point_in_polygon_real(q, p, n)       // 1 inside, 0 on the boundary, -1 outside
 *   circle_line_intersection_real(c, r, a, b, out)            // returns 0, 1 or 2 points
 *   circle_circle_intersection_real(c1, r1, c2, r2, out)      // 0, 1, 2 points; 3 = same circle
 *
 * REAL_EPSILON defaults to 1e-9; #define REAL_EPSILON before the include to change it
 * (scale it with your coordinates: 1e-9 suits |coordinates| <= ~1e4).
 * Print with print_double(x, 10) from base.h.
 * ============================================================ */
#ifndef CP_GEOMETRY_REAL_H
#define CP_GEOMETRY_REAL_H
#include "base.h"

#ifndef REAL_EPSILON
#define REAL_EPSILON 1e-9
#endif

typedef struct { double x, y; } RealPoint;

static inline RealPoint make_real_point(double x, double y) { RealPoint p; p.x = x; p.y = y; return p; }
static inline int sign_real(double x) { return (x > REAL_EPSILON) - (x < -REAL_EPSILON); }
static inline RealPoint real_point_add(RealPoint a, RealPoint b) { return make_real_point(a.x + b.x, a.y + b.y); }
static inline RealPoint real_point_subtract(RealPoint a, RealPoint b) { return make_real_point(a.x - b.x, a.y - b.y); }
static inline RealPoint real_point_scale(RealPoint a, double k) { return make_real_point(a.x * k, a.y * k); }
static inline double dot_real(RealPoint a, RealPoint b) { return a.x * b.x + a.y * b.y; }
static inline double cross_real(RealPoint a, RealPoint b) { return a.x * b.y - a.y * b.x; }
static inline double cross_at_real(RealPoint o, RealPoint a, RealPoint b) { return cross_real(real_point_subtract(a, o), real_point_subtract(b, o)); }
static inline double length_real(RealPoint a) { return sqrt(dot_real(a, a)); }
static inline double distance_real(RealPoint a, RealPoint b) { return length_real(real_point_subtract(a, b)); }
static inline double angle_real(RealPoint a) { return atan2(a.y, a.x); }
static inline RealPoint rotate_real(RealPoint a, double t) { double c = cos(t), s = sin(t); return make_real_point(a.x * c - a.y * s, a.x * s + a.y * c); }
static inline bool real_point_equal(RealPoint a, RealPoint b) { return sign_real(a.x - b.x) == 0 && sign_real(a.y - b.y) == 0; }

static inline RealPoint project_real(RealPoint p, RealPoint a, RealPoint b) {
    RealPoint d = real_point_subtract(b, a);
    return real_point_add(a, real_point_scale(d, dot_real(real_point_subtract(p, a), d) / dot_real(d, d)));
}
static inline RealPoint reflect_real(RealPoint p, RealPoint a, RealPoint b) {
    RealPoint q = project_real(p, a, b);
    return real_point_subtract(real_point_scale(q, 2), p);
}
static inline bool line_intersection_real(RealPoint a, RealPoint b, RealPoint c, RealPoint d, RealPoint *q) {
    RealPoint r = real_point_subtract(b, a), s = real_point_subtract(d, c);
    double den = cross_real(r, s);
    if (sign_real(den) == 0) return false;
    *q = real_point_add(a, real_point_scale(r, cross_real(real_point_subtract(c, a), s) / den));
    return true;
}
static inline double distance_point_line_real(RealPoint p, RealPoint a, RealPoint b) { return fabs(cross_at_real(a, b, p)) / distance_real(a, b); }
static inline double distance_point_segment_real(RealPoint p, RealPoint a, RealPoint b) {
    RealPoint d = real_point_subtract(b, a);
    double len2 = dot_real(d, d);
    if (len2 == 0) return distance_real(p, a);
    double t = dot_real(real_point_subtract(p, a), d) / len2;
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    return distance_real(p, real_point_add(a, real_point_scale(d, t)));
}
static inline bool on_segment_real(RealPoint p, RealPoint a, RealPoint b) {
    return sign_real(cross_at_real(a, b, p)) == 0 && sign_real(dot_real(real_point_subtract(a, p), real_point_subtract(b, p))) <= 0;
}
static inline bool segments_intersect_real(RealPoint a, RealPoint b, RealPoint c, RealPoint d) {
    int d1 = sign_real(cross_at_real(a, b, c)), d2 = sign_real(cross_at_real(a, b, d));
    int d3 = sign_real(cross_at_real(c, d, a)), d4 = sign_real(cross_at_real(c, d, b));
    if (d1 * d2 < 0 && d3 * d4 < 0) return true;
    return on_segment_real(c, a, b) || on_segment_real(d, a, b) || on_segment_real(a, c, d) || on_segment_real(b, c, d);
}
static inline double distance_segments_real(RealPoint a, RealPoint b, RealPoint c, RealPoint d) {
    if (segments_intersect_real(a, b, c, d)) return 0;
    double r = distance_point_segment_real(a, c, d), t;
    if ((t = distance_point_segment_real(b, c, d)) < r) r = t;
    if ((t = distance_point_segment_real(c, a, b)) < r) r = t;
    if ((t = distance_point_segment_real(d, a, b)) < r) r = t;
    return r;
}
static inline double polygon_area_real(const RealPoint *p, int n) {
    double s = 0;
    for (int i = 0; i < n; i++) s += cross_real(p[i], p[(i + 1) % n]);
    return s / 2;
}
static inline int point_in_polygon_real(RealPoint q, const RealPoint *p, int n) {
    bool in = false;
    for (int i = 0; i < n; i++) {
        RealPoint a = p[i], b = p[(i + 1) % n];
        if (on_segment_real(q, a, b)) return 0;
        if (a.y > b.y) { RealPoint t = a; a = b; b = t; }
        if (a.y <= q.y && q.y < b.y && cross_at_real(a, b, q) > 0) in = !in;
    }
    return in ? 1 : -1;
}
static inline int circle_line_intersection_real(RealPoint c, double r, RealPoint a, RealPoint b, RealPoint *out) {
    RealPoint h = project_real(c, a, b);
    double d2 = dot_real(real_point_subtract(h, c), real_point_subtract(h, c)), r2 = r * r;
    int s = sign_real(d2 - r2);
    if (s > 0) return 0;
    if (s == 0) { out[0] = h; return 1; }
    RealPoint dir = real_point_subtract(b, a);
    double k = sqrt(r2 - d2) / length_real(dir);
    out[0] = real_point_subtract(h, real_point_scale(dir, k));
    out[1] = real_point_add(h, real_point_scale(dir, k));
    return 2;
}
static inline int circle_circle_intersection_real(RealPoint c1, double r1, RealPoint c2, double r2, RealPoint *out) {
    RealPoint dv = real_point_subtract(c2, c1);
    double d = length_real(dv);
    if (sign_real(d) == 0) return sign_real(r1 - r2) == 0 ? 3 : 0;          /* concentric */
    if (sign_real(d - (r1 + r2)) > 0 || sign_real(fabs(r1 - r2) - d) > 0) return 0;
    double a = (r1 * r1 - r2 * r2 + d * d) / (2 * d);             /* distance from c1 to the chord */
    double h2 = r1 * r1 - a * a;
    RealPoint m = real_point_add(c1, real_point_scale(dv, a / d));
    if (sign_real(d - (r1 + r2)) == 0 || sign_real(fabs(r1 - r2) - d) == 0 || h2 <= 0) { out[0] = m; return 1; }   /* tangent */
    double h = sqrt(h2);
    RealPoint perp = make_real_point(-dv.y / d, dv.x / d);
    out[0] = real_point_add(m, real_point_scale(perp, h));
    out[1] = real_point_subtract(m, real_point_scale(perp, h));
    return 2;
}

#endif /* CP_GEOMETRY_REAL_H */
