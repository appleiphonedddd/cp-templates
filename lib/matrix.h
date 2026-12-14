/* ============================================================
 * matrix.h — square matrices mod MOD, fast exponentiation
 *
 *   Mat A = mat_new(k);  MAT(A, i, j) = ...;
 *   Mat P = mat_pow(&A, e);                      // A^e, O(k^3 log e)
 *   Mat C = mat_mul(&A, &B);                     // allocates C
 *   mat_mul_into(&C, &A, &B);                    // reuses C (C must not alias A or B)
 *   mat_mul_vec(&A, v, out);                     // out = A * v
 *   mat_free(&A);
 *
 * Linear recurrence example (Fibonacci): [F(n+1), F(n)] = [[1,1],[1,0]] * [F(n), F(n-1)]
 *   Mat A = mat_new(2); MAT(A,0,0) = MAT(A,0,1) = MAT(A,1,0) = 1;
 *   Mat P = mat_pow(&A, n);   // F(n) = MAT(P, 0, 1)
 *   Tip: if you only need A^e * v, use mat_pow_vec: O(k^3 log e) but half the work.
 *
 * Speed notes:
 *   - Products are accumulated in unsigned 64-bit and reduced only every
 *     "step" terms (15 terms for MOD < 2^30), not after every multiply.
 *   - i-k-j loop order: the inner loop walks memory sequentially.
 *   - mat_pow keeps three buffers and swaps them: no malloc per multiplication.
 *
 * Extending: for (min,+) / (max,+) "tropical" products (shortest walks with
 * exactly e edges), copy mat_mul_into and replace (+, *) by (min, +).
 * ============================================================ */
#ifndef CP_MATRIX_H
#define CP_MATRIX_H
#include "base.h"

#ifndef MOD
#define MOD MOD1          /* same rule as math.h: #define MOD before including to change it */
#endif

typedef struct { int n; ll *a; } Mat;
#define MAT(M, i, j) ((M).a[(size_t)(i) * (M).n + (j)])

static inline Mat mat_new(int n) {
    Mat m; m.n = n;
    m.a = (ll *)calloc((size_t)n * (size_t)n + 1, sizeof(ll));
    return m;
}
static inline void mat_set_identity(Mat *m) {
    memset(m->a, 0, sizeof(ll) * (size_t)m->n * (size_t)m->n);
    for (int i = 0; i < m->n; i++) m->a[(size_t)i * m->n + i] = 1 % MOD;
}
static inline Mat mat_identity(int n) { Mat m = mat_new(n); mat_set_identity(&m); return m; }
static inline Mat mat_copy(const Mat *A) {
    Mat m = mat_new(A->n);
    memcpy(m.a, A->a, sizeof(ll) * (size_t)A->n * (size_t)A->n);
    return m;
}
/* how many products (each < MOD^2) fit in a ull on top of a reduced value */
static inline int mat_step_(void) {
    ull m1 = (ull)(MOD - 1);
    if (m1 == 0) return 1 << 30;
    ull s = (ULLONG_MAX - (ull)MOD) / (m1 * m1);
    return s > (1u << 30) ? (1 << 30) : (int)(s < 1 ? 1 : s);
}
/* C = A * B; entries of A and B must be in [0, MOD). C must not alias A or B. */
static inline void mat_mul_into(Mat *C, const Mat *A, const Mat *B) {
    int n = A->n, step = mat_step_();
    ull *acc = (ull *)malloc(sizeof(ull) * (size_t)(n > 0 ? n : 1));
    for (int i = 0; i < n; i++) {
        memset(acc, 0, sizeof(ull) * (size_t)n);
        const ll *ai = A->a + (size_t)i * n;
        for (int k = 0, cnt = 0; k < n; k++) {
            ull x = (ull)ai[k];
            if (x == 0) continue;
            const ll *bk = B->a + (size_t)k * n;
            for (int j = 0; j < n; j++) acc[j] += x * (ull)bk[j];
            if (++cnt == step) { cnt = 0; for (int j = 0; j < n; j++) acc[j] %= (ull)MOD; }
        }
        ll *ci = C->a + (size_t)i * n;
        for (int j = 0; j < n; j++) ci[j] = (ll)(acc[j] % (ull)MOD);
    }
    free(acc);
}
static inline Mat mat_mul(const Mat *A, const Mat *B) {
    Mat C = mat_new(A->n);
    mat_mul_into(&C, A, B);
    return C;
}
static inline Mat mat_pow(const Mat *A, ll e) {
    int n = A->n;
    Mat R = mat_identity(n), B = mat_copy(A), T = mat_new(n);
    while (e > 0) {
        if (e & 1) { mat_mul_into(&T, &R, &B); ll *t = R.a; R.a = T.a; T.a = t; }
        e >>= 1;
        if (e) { mat_mul_into(&T, &B, &B); ll *t = B.a; B.a = T.a; T.a = t; }
    }
    free(B.a); free(T.a);
    return R;
}
static inline void mat_mul_vec(const Mat *A, const ll *v, ll *out) {
    int n = A->n, step = mat_step_();
    for (int i = 0; i < n; i++) {
        ull s = 0;
        const ll *ai = A->a + (size_t)i * n;
        for (int j = 0, cnt = 0; j < n; j++) {
            s += (ull)ai[j] * (ull)v[j];
            if (++cnt == step) { cnt = 0; s %= (ull)MOD; }
        }
        out[i] = (ll)(s % (ull)MOD);
    }
}
/* out = A^e * v without forming A^e: squares A and applies the needed powers to v */
static inline void mat_pow_vec(const Mat *A, ll e, const ll *v, ll *out) {
    int n = A->n;
    Mat B = mat_copy(A), T = mat_new(n);
    ll *cur = (ll *)malloc(sizeof(ll) * (size_t)(n > 0 ? n : 1)), *tmp = (ll *)malloc(sizeof(ll) * (size_t)(n > 0 ? n : 1));
    memcpy(cur, v, sizeof(ll) * (size_t)n);
    while (e > 0) {
        if (e & 1) { mat_mul_vec(&B, cur, tmp); ll *t = cur; cur = tmp; tmp = t; }
        e >>= 1;
        if (e) { mat_mul_into(&T, &B, &B); ll *t = B.a; B.a = T.a; T.a = t; }
    }
    memcpy(out, cur, sizeof(ll) * (size_t)n);
    free(cur); free(tmp); free(B.a); free(T.a);
}
static inline void mat_free(Mat *A) { free(A->a); A->a = NULL; }

#endif /* CP_MATRIX_H */
