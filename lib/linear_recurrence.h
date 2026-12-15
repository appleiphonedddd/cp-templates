/* ============================================================
 * linear_recurrence.h — N-th term of a linear recurrence, and finding the recurrence
 *
 * Recurrence of order d:  a[n] = c[0]*a[n-1] + c[1]*a[n-2] + ... + c[d-1]*a[n-d]
 * Inputs: a[0..d-1] (initial terms), c[0..d-1] (coefficients), N up to 1e18.
 *
 *   kitamasa(a, c, d, N)          any prime MOD (number_theory.h), O(d^2 log N)     d up to ~2000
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
#ifndef CP_LINEAR_RECURRENCE_H
#define CP_LINEAR_RECURRENCE_H
#include "base.h"
#include "number_theory.h"
#include "convolution.h"

/* how many products (each < MOD^2) fit in a unsigned long long on top of a reduced value */
static inline int kt_step_(void) {
    unsigned long long m1 = (unsigned long long)(MOD - 1);
    if (m1 == 0) return 1 << 30;
    unsigned long long s = (ULLONG_MAX - (unsigned long long)MOD) / (m1 * m1);
    return s > (1u << 30) ? (1 << 30) : (int)(s < 1 ? 1 : s);
}
/* out = A * B mod (x^d - c0 x^{d-1} - ... - c_{d-1}); A, B, c reduced; tmp has 2d entries */
static inline void kt_mulmod_(const long long *A, const long long *B, const long long *c, int d, long long *out, unsigned long long *tmp) {
    int step = kt_step_(), len = 2 * d - 1;
    memset(tmp, 0, sizeof(unsigned long long) * (size_t)len);
    for (int i = 0, cnt = 0; i < d; i++) {
        unsigned long long x = (unsigned long long)A[i];
        if (!x) continue;
        for (int j = 0; j < d; j++) tmp[i + j] += x * (unsigned long long)B[j];
        if (++cnt == step) { cnt = 0; for (int k = 0; k < len; k++) tmp[k] %= (unsigned long long)MOD; }
    }
    for (int k = 0; k < len; k++) tmp[k] %= (unsigned long long)MOD;
    for (int i = len - 1, cnt = 0; i >= d; i--) {     /* x^d = c0 x^{d-1} + ... + c_{d-1} */
        unsigned long long t = tmp[i] % (unsigned long long)MOD;
        tmp[i] = 0;
        if (!t) continue;
        for (int j = 0; j < d; j++) tmp[i - 1 - j] += t * (unsigned long long)c[j];
        if (++cnt == step) { cnt = 0; for (int k = 0; k < i; k++) tmp[k] %= (unsigned long long)MOD; }
    }
    for (int k = 0; k < d; k++) out[k] = (long long)(tmp[k] % (unsigned long long)MOD);
}
/* a[N] for N < d, written so the compiler never sees an unchecked a[N] */
static inline long long kt_initial_(const long long *a, int d, long long N, long long mod) {
    for (int i = 0; i < d; i++) if (i == N) { long long v = a[i] % mod; return v < 0 ? v + mod : v; }
    return 0;
}
static inline long long kitamasa(const long long *a, const long long *c, int d, long long N) {
    if (d <= 0 || N < 0) return 0;
    if (N < d) return kt_initial_(a, d, N, MOD);
    long long *cc = (long long *)malloc(sizeof(long long) * (size_t)d), *res = (long long *)calloc((size_t)d, sizeof(long long));
    long long *base = (long long *)calloc((size_t)d, sizeof(long long)), *t = (long long *)malloc(sizeof(long long) * (size_t)d);
    unsigned long long *tmp = (unsigned long long *)malloc(sizeof(unsigned long long) * (size_t)(2 * d));
    for (int i = 0; i < d; i++) cc[i] = mod_normalize(c[i], MOD);
    res[0] = 1 % MOD;                              /* polynomial 1 */
    if (d >= 2) base[1] = 1; else base[0] = cc[0]; /* x mod P (for d = 1, x = c0) */
    while (N > 0) {
        if (N & 1) { kt_mulmod_(res, base, cc, d, t, tmp); memcpy(res, t, sizeof(long long) * (size_t)d); }
        N >>= 1;
        if (N) { kt_mulmod_(base, base, cc, d, t, tmp); memcpy(base, t, sizeof(long long) * (size_t)d); }
    }
    long long ans = 0;
    for (int i = 0; i < d; i++) ans = (ans + res[i] * mod_normalize(a[i], MOD)) % MOD;
    free(cc); free(res); free(base); free(t); free(tmp);
    return ans;
}

/* Bostan-Mori: a[N] = [x^N] P(x) / Q(x), halving N with one Q(-x) trick per step */
static inline long long bostan_mori(const long long *a, const long long *c, int d, long long N) {
    const long long M = NTT_MOD;
    if (d <= 0 || N < 0) return 0;
    if (N < d) return kt_initial_(a, d, N, M);
    long long *Q = (long long *)calloc((size_t)d + 1, sizeof(long long)), *Qm = (long long *)calloc((size_t)d + 1, sizeof(long long));
    long long *P = (long long *)calloc((size_t)d, sizeof(long long)), *A = (long long *)calloc((size_t)d, sizeof(long long));
    long long *U = (long long *)calloc((size_t)(3 * d + 2), sizeof(long long)), *V = (long long *)calloc((size_t)(3 * d + 2), sizeof(long long));
    Q[0] = 1;
    for (int j = 1; j <= d; j++) { long long v = c[j - 1] % M; if (v < 0) v += M; Q[j] = v ? M - v : 0; }
    for (int i = 0; i < d; i++) { long long v = a[i] % M; A[i] = v < 0 ? v + M : v; }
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
    long long ans = P[0];                                  /* Q[0] stays 1 */
    free(Q); free(Qm); free(P); free(A); free(U); free(V);
    return ans;
}

/* shortest c[0..L-1] with s[i] = sum_j c[j] * s[i-1-j] for all L <= i < n (MOD prime); returns L */
static inline int berlekamp_massey(const long long *s, int n, long long *c) {
    if (n <= 0) return 0;
    long long *C = (long long *)calloc((size_t)n + 1, sizeof(long long)), *B = (long long *)calloc((size_t)n + 1, sizeof(long long));
    long long *T = (long long *)malloc(sizeof(long long) * (size_t)(n + 1));
    C[0] = B[0] = 1;
    int L = 0, m = 1;
    long long b = 1;
    for (int i = 0; i < n; i++) {
        long long dlt = mod_normalize(s[i], MOD);
        for (int j = 1; j <= L; j++) dlt = (dlt + C[j] * mod_normalize(s[i - j], MOD)) % MOD;
        if (dlt == 0) { m++; continue; }
        long long coef = dlt * mod_inverse(b) % MOD;
        if (2 * L <= i) {
            memcpy(T, C, sizeof(long long) * (size_t)(n + 1));
            for (int j = m; j <= n; j++) C[j] = mod_normalize(C[j] - coef * B[j - m], MOD);
            L = i + 1 - L; memcpy(B, T, sizeof(long long) * (size_t)(n + 1)); b = dlt; m = 1;
        } else {
            for (int j = m; j <= n; j++) C[j] = mod_normalize(C[j] - coef * B[j - m], MOD);
            m++;
        }
    }
    for (int j = 1; j <= L; j++) c[j - 1] = C[j] ? MOD - C[j] : 0;
    free(C); free(B); free(T);
    return L;
}
static inline long long guess_nth_term(const long long *s, int n, long long N) {
    if (n <= 0 || N < 0) return 0;
    if (N < n) return kt_initial_(s, n, N, MOD);
    long long *c = (long long *)malloc(sizeof(long long) * (size_t)(n + 1));
    int L = berlekamp_massey(s, n, c);
    long long ans = kitamasa(s, c, L, N);
    free(c);
    return ans;
}

#endif /* CP_LINEAR_RECURRENCE_H */
