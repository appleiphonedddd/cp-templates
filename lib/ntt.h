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
 * Any modulus and exact results (three NTT primes + Chinese remainder):
 *   convolution_anymod(a, na, b, nb, c, 1000000007)   // any mod < 2^31, e.g. 1e9+7
 *   convolution_ll(a, na, b, nb, c)                   // exact, if every c[k] fits in long long
 *   (about 3x the time of one convolution_mod)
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

/* ---------- three-prime convolution ---------- */
#define NTT_P1 754974721LL   /* 45 * 2^24 + 1, g = 11 */
#define NTT_P2 167772161LL   /*  5 * 2^25 + 1, g = 3  */
#define NTT_P3 469762049LL   /*  7 * 2^26 + 1, g = 3  */
static inline ll ntt_inv_mod_(ll a, ll m) {   /* m prime */
    ll r = 1, e = m - 2; a %= m; if (a < 0) a += m;
    while (e) { if (e & 1) r = r * a % m; a = a * a % m; e >>= 1; }
    return r;
}
static inline void ntt_three_(const ll *a, int na, const ll *b, int nb, ll *c1, ll *c2, ll *c3) {
    convolution_mod(a, na, b, nb, c1, NTT_P1, 11);
    convolution_mod(a, na, b, nb, c2, NTT_P2, 3);
    convolution_mod(a, na, b, nb, c3, NTT_P3, 3);
}
/* c[k] = (sum a[i] * b[k-i]) mod `mod`, for any mod in [1, 2^31); exact while
 * min(na, nb) * mod^2 < P1 * P2 * P3 (~2^89), i.e. always for lengths <= 2^23 */
static inline void convolution_anymod(const ll *a, int na, const ll *b, int nb, ll *c, ll mod) {
    if (na == 0 || nb == 0) return;
    int need = na + nb - 1;
    ll *ra = (ll *)malloc(sizeof(ll) * (size_t)na), *rb = (ll *)malloc(sizeof(ll) * (size_t)nb);
    for (int i = 0; i < na; i++) { ll v = a[i] % mod; ra[i] = v < 0 ? v + mod : v; }
    for (int i = 0; i < nb; i++) { ll v = b[i] % mod; rb[i] = v < 0 ? v + mod : v; }
    ll *c1 = (ll *)malloc(sizeof(ll) * (size_t)need), *c2 = (ll *)malloc(sizeof(ll) * (size_t)need), *c3 = (ll *)malloc(sizeof(ll) * (size_t)need);
    ntt_three_(ra, na, rb, nb, c1, c2, c3);
    const ll i1_2 = ntt_inv_mod_(NTT_P1, NTT_P2);
    const ll i12_3 = ntt_inv_mod_(NTT_P1 % NTT_P3 * (NTT_P2 % NTT_P3) % NTT_P3, NTT_P3);
    const ll p12_mod = NTT_P1 % mod * (NTT_P2 % mod) % mod, p1_mod = NTT_P1 % mod;
    for (int i = 0; i < need; i++) {   /* Garner: x = r1 + P1*k2 + P1*P2*k3 */
        ll k2 = (c2[i] - c1[i] % NTT_P2 + NTT_P2) % NTT_P2 * i1_2 % NTT_P2;
        ll x12 = c1[i] + NTT_P1 * k2;                                  /* < P1 * P2 < 2^57 */
        ll k3 = ((c3[i] - x12 % NTT_P3) % NTT_P3 + NTT_P3) % NTT_P3 * i12_3 % NTT_P3;
        c[i] = (c1[i] % mod + p1_mod * (k2 % mod) % mod + p12_mod * (k3 % mod)) % mod;
    }
    free(ra); free(rb); free(c1); free(c2); free(c3);
}
/* exact integer convolution (inputs may be negative); correct whenever every
 * true c[k] fits in long long. Same Garner trick as AtCoder Library. */
static inline void convolution_ll(const ll *a, int na, const ll *b, int nb, ll *c) {
    if (na == 0 || nb == 0) return;
    int need = na + nb - 1;
    ll *c1 = (ll *)malloc(sizeof(ll) * (size_t)need), *c2 = (ll *)malloc(sizeof(ll) * (size_t)need), *c3 = (ll *)malloc(sizeof(ll) * (size_t)need);
    ntt_three_(a, na, b, nb, c1, c2, c3);
    const ull M1 = (ull)NTT_P1, M2 = (ull)NTT_P2, M3 = (ull)NTT_P3;
    const ull M2M3 = M2 * M3, M1M3 = M1 * M3, M1M2 = M1 * M2, M1M2M3 = M1 * M2 * M3;   /* last one wraps mod 2^64 */
    const ull i1 = (ull)ntt_inv_mod_((ll)(M2M3 % M1), (ll)M1);
    const ull i2 = (ull)ntt_inv_mod_((ll)(M1M3 % M2), (ll)M2);
    const ull i3 = (ull)ntt_inv_mod_((ll)(M1M2 % M3), (ll)M3);
    const ull offset[5] = {0, 0, M1M2M3, 2 * M1M2M3, 3 * M1M2M3};
    for (int i = 0; i < need; i++) {
        ull x = 0;
        x += ((ull)c1[i] * i1) % M1 * M2M3;
        x += ((ull)c2[i] * i2) % M2 * M1M3;
        x += ((ull)c3[i] * i3) % M3 * M1M2;
        ll sx = (ll)x % (ll)M1; if (sx < 0) sx += (ll)M1;   /* x read as signed, mod M1 */
        ll diff = c1[i] - sx;
        if (diff < 0) diff += (ll)M1;
        x -= offset[diff % 5];
        c[i] = (ll)x;
    }
    free(c1); free(c2); free(c3);
}

#endif /* CP_NTT_H */
