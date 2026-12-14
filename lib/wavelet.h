/* ============================================================
 * wavelet.h — wavelet matrix: static array, fast order-statistic queries
 *
 *   Wavelet w; wm_init(&w, a, n);        // values must be in [0, 2^62)
 *   wm_kth(&w, l, r, k);                 // k-th smallest (0-indexed) in a[l, r)
 *   wm_kth_largest(&w, l, r, k);
 *   wm_count_less(&w, l, r, x);          // how many a[i] < x in [l, r)
 *   wm_range_freq(&w, l, r, lo, hi);     // how many a[i] in [lo, hi) in [l, r)
 *   wm_prev_value(&w, l, r, x);          // largest a[i] <  x in [l, r), or -1
 *   wm_next_value(&w, l, r, x);          // smallest a[i] >= x in [l, r), or -1
 *
 * Every query is O(log V) where V is the value range. With negative or huge
 * values, coordinate-compress first (sort.h compress_ll), which also makes
 * log V = log n and the structure smaller.
 *
 * Memory: about n * log V / 8 bytes (+ 1/16 for rank counters), e.g.
 * 5e5 values < 2^20 -> ~1.4 MB. The array cannot change; for updates over
 * time or "versions", see pseg.h.
 * ============================================================ */
#ifndef CP_WAVELET_H
#define CP_WAVELET_H
#include "base.h"

#if defined(__GNUC__) || defined(__clang__)
#define CP_POPCOUNT64(x) __builtin_popcountll(x)
#else
static inline int cp_popcount64_(uint64_t x) { int c = 0; while (x) { x &= x - 1; c++; } return c; }
#define CP_POPCOUNT64(x) cp_popcount64_(x)
#endif

typedef struct {
    int n, lg, words;
    uint64_t *bits;     /* bits[b * words + w]: bit vector of level b (b = value bit) */
    int *cnt;           /* cnt[b * (words + 1) + w]: number of ones before word w */
    int *zeros;         /* zeros[b]: number of zero bits on level b */
} Wavelet;

static inline int wm_rank1_(const Wavelet *W, int b, int i) {   /* ones in level b, positions [0, i) */
    const uint64_t *bv = W->bits + (size_t)b * W->words;
    const int *c = W->cnt + (size_t)b * (W->words + 1);
    int w = i >> 6, r = i & 63;
    return c[w] + (r ? CP_POPCOUNT64(bv[w] & ((1ULL << r) - 1)) : 0);
}
static inline void wm_init(Wavelet *W, const ll *a, int n) {
    ll mx = 0;
    for (int i = 0; i < n; i++) { CP_ASSERT(a[i] >= 0, "wm_init: values must be >= 0 (compress first)"); if (a[i] > mx) mx = a[i]; }
    int lg = 1;
    while (lg < 62 && (1LL << lg) <= mx) lg++;
    W->n = n; W->lg = lg; W->words = (n >> 6) + 1;
    W->bits = (uint64_t *)calloc((size_t)lg * (size_t)W->words, sizeof(uint64_t));
    W->cnt = (int *)calloc((size_t)lg * (size_t)(W->words + 1), sizeof(int));
    W->zeros = (int *)calloc((size_t)lg, sizeof(int));
    ll *cur = (ll *)malloc(sizeof(ll) * (size_t)(n + 1)), *nxt = (ll *)malloc(sizeof(ll) * (size_t)(n + 1));
    memcpy(cur, a, sizeof(ll) * (size_t)n);
    for (int b = lg - 1; b >= 0; b--) {
        uint64_t *bv = W->bits + (size_t)b * W->words;
        int *c = W->cnt + (size_t)b * (W->words + 1);
        int z = 0;
        for (int i = 0; i < n; i++) {
            if ((cur[i] >> b) & 1) bv[i >> 6] |= 1ULL << (i & 63);
            else z++;
        }
        for (int w = 0; w < W->words; w++) c[w + 1] = c[w] + CP_POPCOUNT64(bv[w]);
        W->zeros[b] = z;
        int zi = 0, oi = z;                     /* stable partition: zeros first, then ones */
        for (int i = 0; i < n; i++) {
            if ((cur[i] >> b) & 1) nxt[oi++] = cur[i];
            else nxt[zi++] = cur[i];
        }
        ll *t = cur; cur = nxt; nxt = t;
    }
    free(cur); free(nxt);
}
static inline ll wm_kth(const Wavelet *W, int l, int r, int k) {   /* 0 <= k < r - l */
    CP_ASSERT(0 <= l && l < r && r <= W->n && 0 <= k && k < r - l, "wm_kth: bad range or k");
    ll res = 0;
    for (int b = W->lg - 1; b >= 0; b--) {
        int l1 = wm_rank1_(W, b, l), r1 = wm_rank1_(W, b, r);
        int c0 = (r - r1) - (l - l1);
        if (k < c0) { l -= l1; r -= r1; }
        else { k -= c0; res |= 1LL << b; l = W->zeros[b] + l1; r = W->zeros[b] + r1; }
    }
    return res;
}
static inline ll wm_kth_largest(const Wavelet *W, int l, int r, int k) { return wm_kth(W, l, r, (r - l) - 1 - k); }
static inline int wm_count_less(const Wavelet *W, int l, int r, ll x) {
    if (x <= 0 || l >= r) return 0;
    if (x >= (1LL << W->lg)) return r - l;
    int res = 0;
    for (int b = W->lg - 1; b >= 0; b--) {
        int l1 = wm_rank1_(W, b, l), r1 = wm_rank1_(W, b, r);
        if ((x >> b) & 1) { res += (r - r1) - (l - l1); l = W->zeros[b] + l1; r = W->zeros[b] + r1; }
        else { l -= l1; r -= r1; }
    }
    return res;
}
static inline int wm_range_freq(const Wavelet *W, int l, int r, ll lo, ll hi) {
    if (lo >= hi) return 0;
    return wm_count_less(W, l, r, hi) - wm_count_less(W, l, r, lo);
}
static inline ll wm_prev_value(const Wavelet *W, int l, int r, ll x) {
    int c = wm_count_less(W, l, r, x);
    return c == 0 ? -1 : wm_kth(W, l, r, c - 1);
}
static inline ll wm_next_value(const Wavelet *W, int l, int r, ll x) {
    int c = wm_count_less(W, l, r, x);
    return c == r - l ? -1 : wm_kth(W, l, r, c);
}
static inline void wm_free(Wavelet *W) { free(W->bits); free(W->cnt); free(W->zeros); }

#endif /* CP_WAVELET_H */
