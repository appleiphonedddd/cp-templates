/* ============================================================
 * matrix.h — square matrices mod MOD, fast exponentiation
 *
 *   Matrix A = matrix_new(k);  MATRIX_AT(A, i, j) = ...;
 *   Matrix P = matrix_power(&A, e);                      // A^e, O(k^3 log e)
 *   Matrix C = matrix_multiply(&A, &B);                     // allocates C
 *   matrix_multiply_into(&C, &A, &B);                    // reuses C (C must not alias A or B)
 *   matrix_multiply_vector(&A, v, out);                     // out = A * v
 *   matrix_free(&A);
 *
 * Linear recurrence example (Fibonacci): [F(n+1), F(n)] = [[1,1],[1,0]] * [F(n), F(n-1)]
 *   Matrix A = matrix_new(2); MATRIX_AT(A,0,0) = MATRIX_AT(A,0,1) = MATRIX_AT(A,1,0) = 1;
 *   Matrix P = matrix_power(&A, n);   // F(n) = MATRIX_AT(P, 0, 1)
 *   Tip: if you only need A^e * v, use matrix_power_vector: O(k^3 log e) but half the work.
 *
 * Speed notes:
 *   - Products are accumulated in unsigned 64-bit and reduced only every
 *     "step" terms (15 terms for MOD < 2^30), not after every multiply.
 *   - i-k-j loop order: the inner loop walks memory sequentially.
 *   - matrix_power keeps three buffers and swaps them: no malloc per multiplication.
 *
 * Extending: for (min,+) / (max,+) "tropical" products (shortest walks with
 * exactly e edges), copy matrix_multiply_into and replace (+, *) by (min, +).
 * ============================================================ */
#ifndef CP_MATRIX_H
#define CP_MATRIX_H
#include "base.h"

#ifndef MOD
#define MOD MOD_998244353          /* same rule as number_theory.h: #define MOD before including to change it */
#endif

typedef struct { int n; long long *a; } Matrix;
#define MATRIX_AT(M, i, j) ((M).a[(size_t)(i) * (M).n + (j)])

static inline Matrix matrix_new(int n) {
    Matrix m; m.n = n;
    m.a = (long long *)calloc((size_t)n * (size_t)n + 1, sizeof(long long));
    return m;
}
static inline void matrix_set_identity(Matrix *m) {
    memset(m->a, 0, sizeof(long long) * (size_t)m->n * (size_t)m->n);
    for (int i = 0; i < m->n; i++) m->a[(size_t)i * m->n + i] = 1 % MOD;
}
static inline Matrix matrix_identity(int n) { Matrix m = matrix_new(n); matrix_set_identity(&m); return m; }
static inline Matrix matrix_copy(const Matrix *A) {
    Matrix m = matrix_new(A->n);
    memcpy(m.a, A->a, sizeof(long long) * (size_t)A->n * (size_t)A->n);
    return m;
}
/* how many products (each < MOD^2) fit in a unsigned long long on top of a reduced value */
static inline int matrix_step_(void) {
    unsigned long long m1 = (unsigned long long)(MOD - 1);
    if (m1 == 0) return 1 << 30;
    unsigned long long s = (ULLONG_MAX - (unsigned long long)MOD) / (m1 * m1);
    return s > (1u << 30) ? (1 << 30) : (int)(s < 1 ? 1 : s);
}
/* C = A * B; entries of A and B must be in [0, MOD). C must not alias A or B. */
static inline void matrix_multiply_into(Matrix *C, const Matrix *A, const Matrix *B) {
    int n = A->n, step = matrix_step_();
    unsigned long long *acc = (unsigned long long *)malloc(sizeof(unsigned long long) * (size_t)(n > 0 ? n : 1));
    for (int i = 0; i < n; i++) {
        memset(acc, 0, sizeof(unsigned long long) * (size_t)n);
        const long long *ai = A->a + (size_t)i * n;
        for (int k = 0, cnt = 0; k < n; k++) {
            unsigned long long x = (unsigned long long)ai[k];
            if (x == 0) continue;
            const long long *bk = B->a + (size_t)k * n;
            for (int j = 0; j < n; j++) acc[j] += x * (unsigned long long)bk[j];
            if (++cnt == step) { cnt = 0; for (int j = 0; j < n; j++) acc[j] %= (unsigned long long)MOD; }
        }
        long long *ci = C->a + (size_t)i * n;
        for (int j = 0; j < n; j++) ci[j] = (long long)(acc[j] % (unsigned long long)MOD);
    }
    free(acc);
}
static inline Matrix matrix_multiply(const Matrix *A, const Matrix *B) {
    Matrix C = matrix_new(A->n);
    matrix_multiply_into(&C, A, B);
    return C;
}
static inline Matrix matrix_power(const Matrix *A, long long e) {
    int n = A->n;
    Matrix R = matrix_identity(n), B = matrix_copy(A), T = matrix_new(n);
    while (e > 0) {
        if (e & 1) { matrix_multiply_into(&T, &R, &B); long long *t = R.a; R.a = T.a; T.a = t; }
        e >>= 1;
        if (e) { matrix_multiply_into(&T, &B, &B); long long *t = B.a; B.a = T.a; T.a = t; }
    }
    free(B.a); free(T.a);
    return R;
}
static inline void matrix_multiply_vector(const Matrix *A, const long long *v, long long *out) {
    int n = A->n, step = matrix_step_();
    for (int i = 0; i < n; i++) {
        unsigned long long s = 0;
        const long long *ai = A->a + (size_t)i * n;
        for (int j = 0, cnt = 0; j < n; j++) {
            s += (unsigned long long)ai[j] * (unsigned long long)v[j];
            if (++cnt == step) { cnt = 0; s %= (unsigned long long)MOD; }
        }
        out[i] = (long long)(s % (unsigned long long)MOD);
    }
}
/* out = A^e * v without forming A^e: squares A and applies the needed powers to v */
static inline void matrix_power_vector(const Matrix *A, long long e, const long long *v, long long *out) {
    int n = A->n;
    Matrix B = matrix_copy(A), T = matrix_new(n);
    long long *cur = (long long *)malloc(sizeof(long long) * (size_t)(n > 0 ? n : 1)), *tmp = (long long *)malloc(sizeof(long long) * (size_t)(n > 0 ? n : 1));
    memcpy(cur, v, sizeof(long long) * (size_t)n);
    while (e > 0) {
        if (e & 1) { matrix_multiply_vector(&B, cur, tmp); long long *t = cur; cur = tmp; tmp = t; }
        e >>= 1;
        if (e) { matrix_multiply_into(&T, &B, &B); long long *t = B.a; B.a = T.a; T.a = t; }
    }
    memcpy(out, cur, sizeof(long long) * (size_t)n);
    free(cur); free(tmp); free(B.a); free(T.a);
}
static inline void matrix_free(Matrix *A) { free(A->a); A->a = NULL; }

#endif /* CP_MATRIX_H */
