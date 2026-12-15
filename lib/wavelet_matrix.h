/* ============================================================
 * wavelet_matrix.h — wavelet matrix: static array, fast order-statistic queries
 *
 *   WaveletMatrix w; wavelet_init(&w, a, n);        // values must be in [0, 2^62)
 *   wavelet_kth_smallest(&w, l, r, k);                 // k-th smallest (0-indexed) in a[l, r)
 *   wavelet_kth_largest(&w, l, r, k);
 *   wavelet_count_less(&w, l, r, x);          // how many a[i] < x in [l, r)
 *   wavelet_range_count(&w, l, r, lo, hi);     // how many a[i] in [lo, hi) in [l, r)
 *   wavelet_previous_value(&w, l, r, x);          // largest a[i] <  x in [l, r), or -1
 *   wavelet_next_value(&w, l, r, x);          // smallest a[i] >= x in [l, r), or -1
 *
 * Every query is O(log V) where V is the value range. With negative or huge
 * values, coordinate-compress first (sort.h compress_long_long), which also makes
 * log V = log n and the structure smaller.
 *
 * Memory: about n * log V / 8 bytes (+ 1/16 for rank counters), e.g.
 * 5e5 values < 2^20 -> ~1.4 MB. The array cannot change; for updates over
 * time or "versions", see persistent_segment_tree.h.
 * ============================================================ */
#ifndef CP_WAVELET_MATRIX_H
#define CP_WAVELET_MATRIX_H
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
} WaveletMatrix;

static inline int wavelet_rank1_(const WaveletMatrix *W, int b, int i) {   /* ones in level b, positions [0, i) */
    const uint64_t *bv = W->bits + (size_t)b * W->words;
    const int *c = W->cnt + (size_t)b * (W->words + 1);
    int w = i >> 6, r = i & 63;
    return c[w] + (r ? CP_POPCOUNT64(bv[w] & ((1ULL << r) - 1)) : 0);
}
static inline void wavelet_init(WaveletMatrix *W, const long long *a, int n) {
    long long mx = 0;
    for (int i = 0; i < n; i++) { CP_ASSERT(a[i] >= 0, "wavelet_init: values must be >= 0 (compress first)"); if (a[i] > mx) mx = a[i]; }
    int lg = 1;
    while (lg < 62 && (1LL << lg) <= mx) lg++;
    W->n = n; W->lg = lg; W->words = (n >> 6) + 1;
    W->bits = (uint64_t *)calloc((size_t)lg * (size_t)W->words, sizeof(uint64_t));
    W->cnt = (int *)calloc((size_t)lg * (size_t)(W->words + 1), sizeof(int));
    W->zeros = (int *)calloc((size_t)lg, sizeof(int));
    long long *cur = (long long *)malloc(sizeof(long long) * (size_t)(n + 1)), *nxt = (long long *)malloc(sizeof(long long) * (size_t)(n + 1));
    memcpy(cur, a, sizeof(long long) * (size_t)n);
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
        long long *t = cur; cur = nxt; nxt = t;
    }
    free(cur); free(nxt);
}
static inline long long wavelet_kth_smallest(const WaveletMatrix *W, int l, int r, int k) {   /* 0 <= k < r - l */
    CP_ASSERT(0 <= l && l < r && r <= W->n && 0 <= k && k < r - l, "wavelet_kth_smallest: bad range or k");
    long long res = 0;
    for (int b = W->lg - 1; b >= 0; b--) {
        int l1 = wavelet_rank1_(W, b, l), r1 = wavelet_rank1_(W, b, r);
        int c0 = (r - r1) - (l - l1);
        if (k < c0) { l -= l1; r -= r1; }
        else { k -= c0; res |= 1LL << b; l = W->zeros[b] + l1; r = W->zeros[b] + r1; }
    }
    return res;
}
static inline long long wavelet_kth_largest(const WaveletMatrix *W, int l, int r, int k) { return wavelet_kth_smallest(W, l, r, (r - l) - 1 - k); }
static inline int wavelet_count_less(const WaveletMatrix *W, int l, int r, long long x) {
    if (x <= 0 || l >= r) return 0;
    if (x >= (1LL << W->lg)) return r - l;
    int res = 0;
    for (int b = W->lg - 1; b >= 0; b--) {
        int l1 = wavelet_rank1_(W, b, l), r1 = wavelet_rank1_(W, b, r);
        if ((x >> b) & 1) { res += (r - r1) - (l - l1); l = W->zeros[b] + l1; r = W->zeros[b] + r1; }
        else { l -= l1; r -= r1; }
    }
    return res;
}
static inline int wavelet_range_count(const WaveletMatrix *W, int l, int r, long long lo, long long hi) {
    if (lo >= hi) return 0;
    return wavelet_count_less(W, l, r, hi) - wavelet_count_less(W, l, r, lo);
}
static inline long long wavelet_previous_value(const WaveletMatrix *W, int l, int r, long long x) {
    int c = wavelet_count_less(W, l, r, x);
    return c == 0 ? -1 : wavelet_kth_smallest(W, l, r, c - 1);
}
static inline long long wavelet_next_value(const WaveletMatrix *W, int l, int r, long long x) {
    int c = wavelet_count_less(W, l, r, x);
    return c == r - l ? -1 : wavelet_kth_smallest(W, l, r, c);
}
static inline void wavelet_free(WaveletMatrix *W) { free(W->bits); free(W->cnt); free(W->zeros); }

#endif /* CP_WAVELET_MATRIX_H */
