/* ============================================================
 * vector.h — dynamic array (C's vector), generated for any type by a macro
 *
 *   DEFINE_VECTOR(VecPair, Pair)   // your own element type
 *   VecPair v = ZERO_INIT;      // MUST be zero-initialized ({0} also works in C)
 *   VecPair_push(&v, p);  v.a[i];  v.n;  VecPair_pop(&v);  VecPair_free(&v);
 *
 * Predefined: VecInt, VecLongLong
 * ============================================================ */
#ifndef CP_VECTOR_H
#define CP_VECTOR_H
#include "base.h"

#define DEFINE_VECTOR(Name, T)                                                        \
    typedef struct { T *a; int n, cap; } Name;                                     \
    static inline void Name##_reserve(Name *v, int c) {                            \
        if (c <= v->cap) return;                                                   \
        v->cap = c;                                                                \
        v->a = (T *)realloc(v->a, sizeof(T) * (size_t)c);                          \
    }                                                                              \
    static inline void Name##_push(Name *v, T x) {                                 \
        if (v->n == v->cap) Name##_reserve(v, v->cap ? v->cap * 2 : 4);            \
        v->a[v->n++] = x;                                                          \
    }                                                                              \
    static inline T Name##_pop(Name *v) { return v->a[--v->n]; }                   \
    static inline T Name##_back(const Name *v) { return v->a[v->n - 1]; }          \
    static inline void Name##_clear(Name *v) { v->n = 0; }                         \
    static inline void Name##_free(Name *v) { free(v->a); v->a = NULL; v->n = v->cap = 0; } \
    static inline void Name##_resize(Name *v, int n, T fill) {                     \
        Name##_reserve(v, n);                                                      \
        for (int i_ = v->n; i_ < n; i_++) v->a[i_] = fill;                         \
        v->n = n;                                                                  \
    }                                                                              \
    static inline void Name##_reverse(Name *v) {                                   \
        for (int i_ = 0, j_ = v->n - 1; i_ < j_; i_++, j_--) {                     \
            T t_ = v->a[i_]; v->a[i_] = v->a[j_]; v->a[j_] = t_;                   \
        }                                                                          \
    }

DEFINE_VECTOR(VecInt, int)
DEFINE_VECTOR(VecLongLong, long long)

#endif /* CP_VECTOR_H */
