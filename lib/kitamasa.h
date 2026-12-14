/* ============================================================
 * kitamasa.h — N-th term of a linear recurrence, and finding the recurrence
 *
 * Recurrence of order d:  a[n] = c[0]*a[n-1] + c[1]*a[n-2] + ... + c[d-1]*a[n-d]
 * Inputs: a[0..d-1] (initial terms), c[0..d-1] (coefficients), N up to 1e18.
 *
 *   kitamasa(a, c, d, N)          any prime MOD (math.h), O(d^2 log N)     d up to ~2000
 *   bostan_mori(a, c, d, N)       mod 998244353 only,     O(d log d log N) d up to ~1e5
 *   berlekamp_massey(s, n, c)     shortest recurrence that generates s[0..n-1]; returns d
 *   guess_nth_term(s, n, N)       BM on the first n terms, then Kitamasa: a[N]
 *
 * "guess_nth_term" is the contest trick for DP answers that you can compute
 * for small N but need for N = 1e18: compute the first ~2d terms with the DP
 * (where d bounds the recurrence order, e.g. the number of DP states), then
 * let Berlekamp-Massey find the recurrence. Give it at least 2d terms.
 *
 * Fibonacci: a = {0, 1}, c = {1, 1}  ->  kitamasa(a, c, 2, N) = F(N) mod MOD.
 * Compared with matrix.h: same answers, but O(d^2 log N) instead of O(d^3 log N).
 * ============================================================ */
#ifndef CP_KITAMASA_H
#define CP_KITAMASA_H
#include "base.h"
#include "math.h"
#include "ntt.h"

/* how many products (each < MOD^2) fit in a ull on top of a reduced value */
static inline int kt_step_(void) {
    ull m1 = (ull)(MOD - 1);
    if (m1 == 0) return 1 << 30;
    ull s = (ULLONG_MAX - (ull)MOD) / (m1 * m1);
    return s > (1u << 30) ? (1 << 30) : (int)(s < 1 ? 1 : s);
}
/* out = A * B mod (x^d - c0 x^{d-1} - ... - c_{d-1}); A, B, c reduced; tmp has 2d entries */
static inline void kt_mulmod_(const ll *A, const ll *B, const ll *c, int d, ll *out, ull *tmp) {
    int step = kt_step_(), len = 2 * d - 1;
    memset(tmp, 0, sizeof(ull) * (size_t)len);
    for (int i = 0, cnt = 0; i < d; i++) {
        ull x = (ull)A[i];
        if (!x) continue;
        for (int j = 0; j < d; j++) tmp[i + j] += x * (ull)B[j];
        if (++cnt == step) { cnt = 0; for (int k = 0; k < len; k++) tmp[k] %= (ull)MOD; }
    }
    for (int k = 0; k < len; k++) tmp[k] %= (ull)MOD;
    for (int i = len - 1, cnt = 0; i >= d; i--) {     /* x^d = c0 x^{d-1} + ... + c_{d-1} */
        ull t = tmp[i] % (ull)MOD;
        tmp[i] = 0;
        if (!t) continue;
        for (int j = 0; j < d; j++) tmp[i - 1 - j] += t * (ull)c[j];
        if (++cnt == step) { cnt = 0; for (int k = 0; k < i; k++) tmp[k] %= (ull)MOD; }
    }
    for (int k = 0; k < d; k++) out[k] = (ll)(tmp[k] % (ull)MOD);
}
/* a[N] for N < d, written so the compiler never sees an unchecked a[N] */
static inline ll kt_initial_(const ll *a, int d, ll N, ll mod) {
    for (int i = 0; i < d; i++) if (i == N) { ll v = a[i] % mod; return v < 0 ? v + mod : v; }
    return 0;
}
static inline ll kitamasa(const ll *a, const ll *c, int d, ll N) {
    if (d <= 0 || N < 0) return 0;
    if (N < d) return kt_initial_(a, d, N, MOD);
    ll *cc = (ll *)malloc(sizeof(ll) * (size_t)d), *res = (ll *)calloc((size_t)d, sizeof(ll));
    ll *base = (ll *)calloc((size_t)d, sizeof(ll)), *t = (ll *)malloc(sizeof(ll) * (size_t)d);
    ull *tmp = (ull *)malloc(sizeof(ull) * (size_t)(2 * d));
    for (int i = 0; i < d; i++) cc[i] = mod_norm(c[i], MOD);
    res[0] = 1 % MOD;                              /* polynomial 1 */
    if (d >= 2) base[1] = 1; else base[0] = cc[0]; /* x mod P (for d = 1, x = c0) */
    while (N > 0) {
        if (N & 1) { kt_mulmod_(res, base, cc, d, t, tmp); memcpy(res, t, sizeof(ll) * (size_t)d); }
        N >>= 1;
        if (N) { kt_mulmod_(base, base, cc, d, t, tmp); memcpy(base, t, sizeof(ll) * (size_t)d); }
    }
    ll ans = 0;
    for (int i = 0; i < d; i++) ans = (ans + res[i] * mod_norm(a[i], MOD)) % MOD;
    free(cc); free(res); free(base); free(t); free(tmp);
    return ans;
}

/* Bostan-Mori: a[N] = [x^N] P(x) / Q(x), halving N with one Q(-x) trick per step */
static inline ll bostan_mori(const ll *a, const ll *c, int d, ll N) {
    const ll M = NTT_MOD;
    if (d <= 0 || N < 0) return 0;
    if (N < d) return kt_initial_(a, d, N, M);
    ll *Q = (ll *)calloc((size_t)d + 1, sizeof(ll)), *Qm = (ll *)calloc((size_t)d + 1, sizeof(ll));
    ll *P = (ll *)calloc((size_t)d, sizeof(ll)), *A = (ll *)calloc((size_t)d, sizeof(ll));
    ll *U = (ll *)calloc((size_t)(3 * d + 2), sizeof(ll)), *V = (ll *)calloc((size_t)(3 * d + 2), sizeof(ll));
    Q[0] = 1;
    for (int j = 1; j <= d; j++) { ll v = c[j - 1] % M; if (v < 0) v += M; Q[j] = v ? M - v : 0; }
    for (int i = 0; i < d; i++) { ll v = a[i] % M; A[i] = v < 0 ? v + M : v; }
    convolution_mod(A, d, Q, d + 1, U, M, 3);       /* P = A * Q mod x^d */
    for (int i = 0; i < d; i++) P[i] = U[i];
    while (N > 0) {
        for (int i = 0; i <= d; i++) Qm[i] = (i & 1) ? (Q[i] ? M - Q[i] : 0) : Q[i];
        convolution_mod(P, d, Qm, d + 1, U, M, 3);  /* 2d terms */
        convolution_mod(Q, d + 1, Qm, d + 1, V, M, 3);   /* 2d + 1 terms, only even ones non-zero */
        int odd = (int)(N & 1);
        for (int i = 0; i < d; i++) P[i] = (2 * i + odd < 2 * d) ? U[2 * i + odd] : 0;
        for (int i = 0; i <= d; i++) Q[i] = V[2 * i];
        N >>= 1;
    }
    ll ans = P[0];                                  /* Q[0] stays 1 */
    free(Q); free(Qm); free(P); free(A); free(U); free(V);
    return ans;
}

/* shortest c[0..L-1] with s[i] = sum_j c[j] * s[i-1-j] for all L <= i < n (MOD prime); returns L */
static inline int berlekamp_massey(const ll *s, int n, ll *c) {
    if (n <= 0) return 0;
    ll *C = (ll *)calloc((size_t)n + 1, sizeof(ll)), *B = (ll *)calloc((size_t)n + 1, sizeof(ll));
    ll *T = (ll *)malloc(sizeof(ll) * (size_t)(n + 1));
    C[0] = B[0] = 1;
    int L = 0, m = 1;
    ll b = 1;
    for (int i = 0; i < n; i++) {
        ll dlt = mod_norm(s[i], MOD);
        for (int j = 1; j <= L; j++) dlt = (dlt + C[j] * mod_norm(s[i - j], MOD)) % MOD;
        if (dlt == 0) { m++; continue; }
        ll coef = dlt * mod_inv(b) % MOD;
        if (2 * L <= i) {
            memcpy(T, C, sizeof(ll) * (size_t)(n + 1));
            for (int j = m; j <= n; j++) C[j] = mod_norm(C[j] - coef * B[j - m], MOD);
            L = i + 1 - L; memcpy(B, T, sizeof(ll) * (size_t)(n + 1)); b = dlt; m = 1;
        } else {
            for (int j = m; j <= n; j++) C[j] = mod_norm(C[j] - coef * B[j - m], MOD);
            m++;
        }
    }
    for (int j = 1; j <= L; j++) c[j - 1] = C[j] ? MOD - C[j] : 0;
    free(C); free(B); free(T);
    return L;
}
static inline ll guess_nth_term(const ll *s, int n, ll N) {
    if (n <= 0 || N < 0) return 0;
    if (N < n) return kt_initial_(s, n, N, MOD);
    ll *c = (ll *)malloc(sizeof(ll) * (size_t)(n + 1));
    int L = berlekamp_massey(s, n, c);
    ll ans = kitamasa(s, c, L, N);
    free(c);
    return ans;
}

#endif /* CP_KITAMASA_H */
