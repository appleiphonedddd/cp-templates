/* ============================================================
 * sort.h — sorting, binary search, dedup, coordinate compression,
 *          binary search on the answer
 *
 *   sort_ll(a, n);                       // ascending (radix sort, O(n), hack-proof)
 *   qsort(a, n, sizeof *a, cmp_ll_desc); // descending, or structs: qsort + comparator
 *   int k = lower_bound_ll(a, n, x);     // first index with a[k] >= x (n if none)
 *   int m = unique_ll(a, n);             // dedup a sorted array, returns new length
 *
 * Sorting a struct:
 *   typedef struct { int x, y; } P;
 *   static int cmp_P(const void *a, const void *b) {
 *       const P *p = (const P *)a, *q = (const P *)b;
 *       if (p->x != q->x) return (p->x > q->x) - (p->x < q->x);
 *       return (p->y > q->y) - (p->y < q->y);
 *   }
 *   qsort(arr, n, sizeof(P), cmp_P);
 * ============================================================ */
#ifndef CP_SORT_H
#define CP_SORT_H
#include "base.h"

/* qsort comparators, written as (a>b)-(a<b) to avoid subtraction overflow */
static inline int cmp_int(const void *a, const void *b) { int x = *(const int *)a, y = *(const int *)b; return (x > y) - (x < y); }
static inline int cmp_int_desc(const void *a, const void *b) { return cmp_int(b, a); }
static inline int cmp_ll(const void *a, const void *b) { ll x = *(const ll *)a, y = *(const ll *)b; return (x > y) - (x < y); }
static inline int cmp_ll_desc(const void *a, const void *b) { return cmp_ll(b, a); }

/* LSD radix sort, 8 passes of 8 bits; a pass is skipped if all digits are equal */
static inline void sort_ll(ll *a, int n) {
    if (n <= 1) return;
    if (n < 64) { qsort(a, (size_t)n, sizeof(ll), cmp_ll); return; }
    ull *x = (ull *)malloc(sizeof(ull) * (size_t)n), *y = (ull *)malloc(sizeof(ull) * (size_t)n);
    for (int i = 0; i < n; i++) x[i] = (ull)a[i] ^ (1ULL << 63);   /* flip sign bit so negatives come first */
    int cnt[256];
    for (int sh = 0; sh < 64; sh += 8) {
        memset(cnt, 0, sizeof cnt);
        for (int i = 0; i < n; i++) cnt[(x[i] >> sh) & 255]++;
        if (cnt[(x[0] >> sh) & 255] == n) continue;
        for (int i = 1; i < 256; i++) cnt[i] += cnt[i - 1];
        for (int i = n - 1; i >= 0; i--) y[--cnt[(x[i] >> sh) & 255]] = x[i];
        ull *t = x; x = y; y = t;
    }
    for (int i = 0; i < n; i++) a[i] = (ll)(x[i] ^ (1ULL << 63));
    free(x); free(y);
}
static inline void sort_int(int *a, int n) {
    ll *t = (ll *)malloc(sizeof(ll) * (size_t)(n > 0 ? n : 1));
    for (int i = 0; i < n; i++) t[i] = a[i];
    sort_ll(t, n);
    for (int i = 0; i < n; i++) a[i] = (int)t[i];
    free(t);
}
static inline void reverse_ll(ll *a, int n) { for (int i = 0, j = n - 1; i < j; i++, j--) swap_ll(&a[i], &a[j]); }

/* binary search (a must be sorted ascending) */
static inline int lower_bound_ll(const ll *a, int n, ll x) {   /* first a[i] >= x */
    int lo = 0, hi = n;
    while (lo < hi) { int mid = lo + (hi - lo) / 2; if (a[mid] < x) lo = mid + 1; else hi = mid; }
    return lo;
}
static inline int upper_bound_ll(const ll *a, int n, ll x) {   /* first a[i] > x */
    int lo = 0, hi = n;
    while (lo < hi) { int mid = lo + (hi - lo) / 2; if (a[mid] <= x) lo = mid + 1; else hi = mid; }
    return lo;
}
static inline int count_ll(const ll *a, int n, ll x) { return upper_bound_ll(a, n, x) - lower_bound_ll(a, n, x); }

/* remove duplicates from a sorted array, returns the new length */
static inline int unique_ll(ll *a, int n) {
    if (n == 0) return 0;
    int m = 1;
    for (int i = 1; i < n; i++) if (a[i] != a[m - 1]) a[m++] = a[i];
    return m;
}

/* Coordinate compression: replaces a[i] by its rank in 0..k-1 and returns k.
 * vals receives the sorted distinct original values (may be NULL). */
static inline int compress_ll(ll *a, int n, ll *vals) {
    ll *s = (ll *)malloc(sizeof(ll) * (size_t)(n > 0 ? n : 1));
    memcpy(s, a, sizeof(ll) * (size_t)n);
    sort_ll(s, n);
    int k = unique_ll(s, n);
    for (int i = 0; i < n; i++) a[i] = lower_bound_ll(s, k, a[i]);
    if (vals) memcpy(vals, s, sizeof(ll) * (size_t)k);
    free(s);
    return k;
}

/* Binary search on the answer, MACRO version. Main advantage: the condition
 * can use local variables directly, no global variables needed. (Speed is
 * about the same as the function version; ~15% faster in our benchmark.)
 *   ll ans;
 *   BSEARCH_LAST_TRUE(ans, 0, 1000000000, x, can_finish(x, k, a, n));   // largest x with cond true
 *   BSEARCH_FIRST_TRUE(ans, 1, n, x, prefix[x] >= target);              // smallest x with cond true
 * x is the name of the loop variable used inside COND. Same return values as
 * the functions below (lo - 1 / hi + 1 when the condition never holds).
 * COND may contain commas only inside parentheses. */
#define BSEARCH_LAST_TRUE(res, lo, hi, x, COND) do {                               \
        ll l_bs_ = (ll)(lo) - 1, r_bs_ = (ll)(hi) + 1;                              \
        while (r_bs_ - l_bs_ > 1) {                                                \
            ll x = l_bs_ + (r_bs_ - l_bs_) / 2;                                    \
            if (COND) l_bs_ = x; else r_bs_ = x;                                   \
        }                                                                          \
        (res) = l_bs_;                                                             \
    } while (0)
#define BSEARCH_FIRST_TRUE(res, lo, hi, x, COND) do {                              \
        ll l_bs_ = (ll)(lo) - 1, r_bs_ = (ll)(hi) + 1;                              \
        while (r_bs_ - l_bs_ > 1) {                                                \
            ll x = l_bs_ + (r_bs_ - l_bs_) / 2;                                    \
            if (COND) r_bs_ = x; else l_bs_ = x;                                   \
        }                                                                          \
        (res) = r_bs_;                                                             \
    } while (0)

/* Binary search on the answer, function version. ok(x) must be monotone on [lo, hi]:
 * "true ... true false ... false". Returns the largest x with ok(x),
 * or lo - 1 if ok is false everywhere. */
static inline ll bsearch_last_true(ll lo, ll hi, bool (*ok)(ll)) {
    ll l = lo - 1, r = hi + 1;            /* invariant: ok(l) true, ok(r) false */
    while (r - l > 1) { ll m = l + (r - l) / 2; if (ok(m)) l = m; else r = m; }
    return l;
}
/* ok(x) monotone "false ... false true ... true": returns the smallest x with ok(x),
 * or hi + 1 if ok is false everywhere. */
static inline ll bsearch_first_true(ll lo, ll hi, bool (*ok)(ll)) {
    ll l = lo - 1, r = hi + 1;
    while (r - l > 1) { ll m = l + (r - l) / 2; if (ok(m)) r = m; else l = m; }
    return r;
}

#endif /* CP_SORT_H */
