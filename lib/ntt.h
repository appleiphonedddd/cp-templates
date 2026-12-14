/* ============================================================
 * ntt.h — number theoretic transform, polynomial multiplication
 *
 *   ll *c = ALLOC(ll, na + nb - 1);
 *   convolution(a, na, b, nb, c);               // c[k] = sum a[i] * b[k-i] mod 998244353
 *   convolution_mod(a, na, b, nb, c, mod, g);   // another NTT-friendly prime
 *
 * NTT-friendly primes (mod, primitive root g), all < 2^30:
 *   998244353 (g=3)   167772161 (g=3)   469762049 (g=3)   754974721 (g=11)
 * Length limit: na + nb - 1 <= 2^23 for 998244353.
 *
 * Speed notes (why this is fast):
 *   - Montgomery multiplication on 32-bit values: no 64-bit '%' in the hot loop
 *     (64-bit division is very slow, especially on Codeforces' 32-bit compiler).
 *   - Arrays are uint32_t: half the memory traffic of long long.
 *   - Forward transform is decimation-in-frequency and the inverse is
 *     decimation-in-time, so no bit-reversal permutation is needed at all.
 *   - Twiddle tables are cached between calls (same mod, same or smaller size).
 *   - Squaring (a == b) needs only two transforms instead of three.
 *   - Tiny inputs use the naive O(na * nb) product.
 *
 * Extending: exact integer convolution / arbitrary modulus (e.g. 1e9+7) =
 * run convolution_mod with three of the primes above and combine with CRT.
 * ============================================================ */
#ifndef CP_NTT_H
#define CP_NTT_H
#include "base.h"

#define NTT_MOD 998244353LL

typedef uint32_t ntt_u32;
typedef uint64_t ntt_u64;

/* ---------- Montgomery arithmetic, R = 2^32, values kept in [0, mod) ---------- */
typedef struct { ntt_u32 mod, ninv, r2; } NttMont;

static inline NttMont ntt_mont_(ntt_u32 mod) {
    ntt_u32 inv = mod;                                   /* Newton: inv = mod^-1 mod 2^32 */
    for (int i = 0; i < 5; i++) inv *= 2u - mod * inv;
    NttMont M;
    M.mod = mod;
    M.ninv = 0u - inv;
    M.r2 = (ntt_u32)((0ULL - (ntt_u64)mod) % mod);        /* 2^64 mod mod */
    return M;
}
static inline ntt_u32 ntt_reduce_(const NttMont *M, ntt_u64 x) {
    ntt_u32 m = (ntt_u32)x * M->ninv;
    ntt_u32 t = (ntt_u32)((x + (ntt_u64)m * M->mod) >> 32);
    return t >= M->mod ? t - M->mod : t;
}
static inline ntt_u32 ntt_mul_(const NttMont *M, ntt_u32 a, ntt_u32 b) { return ntt_reduce_(M, (ntt_u64)a * b); }
static inline ntt_u32 ntt_to_(const NttMont *M, ntt_u32 a) { return ntt_mul_(M, a, M->r2); }
static inline ntt_u32 ntt_from_(const NttMont *M, ntt_u32 a) { return ntt_reduce_(M, a); }
static inline ntt_u32 ntt_add_(ntt_u32 a, ntt_u32 b, ntt_u32 mod) { ntt_u32 s = a + b; return s >= mod ? s - mod : s; }
static inline ntt_u32 ntt_sub_(ntt_u32 a, ntt_u32 b, ntt_u32 mod) { return a >= b ? a - b : a + mod - b; }
static inline ntt_u32 ntt_pow_(const NttMont *M, ntt_u32 b, ntt_u64 e) {   /* Montgomery form in and out */
    ntt_u32 r = ntt_to_(M, 1);
    while (e) { if (e & 1) r = ntt_mul_(M, r, b); b = ntt_mul_(M, b, b); e >>= 1; }
    return r;
}

/* ---------- cached twiddles: rt[h + j] = w_{2h}^j, irt likewise for the inverse root ---------- */
static ntt_u32 *ntt_rt_ = NULL, *ntt_irt_ = NULL;
static int ntt_rt_n_ = 0;
static ntt_u32 ntt_rt_mod_ = 0;

static inline void ntt_prepare_(const NttMont *M, ntt_u32 g, int n) {
    if (ntt_rt_mod_ == M->mod && ntt_rt_n_ >= n) return;
    free(ntt_rt_); free(ntt_irt_);
    ntt_rt_ = (ntt_u32 *)malloc(sizeof(ntt_u32) * (size_t)(n > 1 ? n : 2));
    ntt_irt_ = (ntt_u32 *)malloc(sizeof(ntt_u32) * (size_t)(n > 1 ? n : 2));
    ntt_rt_n_ = n; ntt_rt_mod_ = M->mod;
    ntt_u32 gm = ntt_to_(M, g);
    for (int h = 1; h < n; h <<= 1) {
        ntt_u32 w = ntt_pow_(M, gm, (M->mod - 1) / (ntt_u32)(2 * h));
        ntt_u32 iw = ntt_pow_(M, w, M->mod - 2);
        ntt_rt_[h] = ntt_irt_[h] = ntt_to_(M, 1);
        for (int j = 1; j < h; j++) {
            ntt_rt_[h + j] = ntt_mul_(M, ntt_rt_[h + j - 1], w);
            ntt_irt_[h + j] = ntt_mul_(M, ntt_irt_[h + j - 1], iw);
        }
    }
}
/* forward, decimation in frequency: natural order in, bit-reversed order out */
static inline void ntt_dif_(const NttMont *M, ntt_u32 *a, int n) {
    const ntt_u32 mod = M->mod;
    for (int h = n >> 1; h >= 1; h >>= 1)
        for (int i = 0; i < n; i += 2 * h) {
            ntt_u32 *x = a + i, *y = a + i + h;
            const ntt_u32 *w = ntt_rt_ + h;
            for (int j = 0; j < h; j++) {
                ntt_u32 u = x[j], v = y[j];
                x[j] = ntt_add_(u, v, mod);
                y[j] = ntt_mul_(M, ntt_sub_(u, v, mod), w[j]);
            }
        }
}
/* inverse, decimation in time: bit-reversed order in, natural order out (without 1/n) */
static inline void ntt_dit_(const NttMont *M, ntt_u32 *a, int n) {
    const ntt_u32 mod = M->mod;
    for (int h = 1; h < n; h <<= 1)
        for (int i = 0; i < n; i += 2 * h) {
            ntt_u32 *x = a + i, *y = a + i + h;
            const ntt_u32 *w = ntt_irt_ + h;
            for (int j = 0; j < h; j++) {
                ntt_u32 u = x[j], v = ntt_mul_(M, y[j], w[j]);
                x[j] = ntt_add_(u, v, mod);
                y[j] = ntt_sub_(u, v, mod);
            }
        }
}

/* c has room for na + nb - 1 values; inputs may be any ll (they are reduced mod first) */
static inline void convolution_mod(const ll *a, int na, const ll *b, int nb, ll *c, ll mod, ll g) {
    if (na == 0 || nb == 0) return;
    int need = na + nb - 1;
    if ((na < nb ? na : nb) <= 40) {   /* small: naive is faster */
        for (int i = 0; i < need; i++) c[i] = 0;
        for (int i = 0; i < na; i++) {
            ll x = a[i] % mod; if (x < 0) x += mod;
            if (x == 0) continue;
            for (int j = 0; j < nb; j++) {
                ll y = b[j] % mod; if (y < 0) y += mod;
                c[i + j] = (c[i + j] + x * y) % mod;
            }
        }
        return;
    }
    NttMont M = ntt_mont_((ntt_u32)mod);
    int n = 1;
    while (n < need) n <<= 1;
    ntt_prepare_(&M, (ntt_u32)g, n);
    bool square = (a == b && na == nb);
    ntt_u32 *fa = (ntt_u32 *)calloc((size_t)n, sizeof(ntt_u32));
    ntt_u32 *fb = square ? fa : (ntt_u32 *)calloc((size_t)n, sizeof(ntt_u32));
    for (int i = 0; i < na; i++) { ll x = a[i] % mod; if (x < 0) x += mod; fa[i] = ntt_to_(&M, (ntt_u32)x); }
    ntt_dif_(&M, fa, n);
    if (!square) {
        for (int i = 0; i < nb; i++) { ll x = b[i] % mod; if (x < 0) x += mod; fb[i] = ntt_to_(&M, (ntt_u32)x); }
        ntt_dif_(&M, fb, n);
    }
    for (int i = 0; i < n; i++) fa[i] = ntt_mul_(&M, fa[i], fb[i]);
    ntt_dit_(&M, fa, n);
    ntt_u32 inv_n = ntt_pow_(&M, ntt_to_(&M, (ntt_u32)n), M.mod - 2);
    for (int i = 0; i < need; i++) c[i] = ntt_from_(&M, ntt_mul_(&M, fa[i], inv_n));
    free(fa);
    if (!square) free(fb);
}
static inline void convolution(const ll *a, int na, const ll *b, int nb, ll *c) {
    convolution_mod(a, na, b, nb, c, NTT_MOD, 3);
}

#endif /* CP_NTT_H */
