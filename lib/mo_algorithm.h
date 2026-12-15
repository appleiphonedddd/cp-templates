/* ============================================================
 * mo_algorithm.h — Mo's algorithm for offline range queries, O((n + q) sqrt n) moves
 *
 * Use it when the answer for [l, r) can be updated in O(1) when the range
 * grows or shrinks by one element (distinct counts, pair counts, mode, ...).
 *
 *   int *L, *R;  (queries are half-open [L[i], R[i]))
 *   int *order = NEW_ARRAY(int, q);
 *   mo_order(n, L, R, q, order);       // processing order of query indices
 *
 *   int cl = 0, cr = 0;                // current window [cl, cr)
 *   for (int t = 0; t < q; t++) {
 *       int i = order[t];
 *       while (cl > L[i]) add(--cl);
 *       while (cr < R[i]) add(cr++);
 *       while (cl < L[i]) remove(cl++);
 *       while (cr > R[i]) remove(--cr);
 *       ans[i] = current_answer;
 *   }
 * (Grow first, then shrink, so the window never becomes negative.)
 *
 * Shorter version (the statements are pasted in; the condition code can use
 * local variables, no globals needed):
 *   MO_LOOP(order, q, L, R, qi, p,
 *           { if (cnt[a[p]]++ == 0) cur++; },      // add element p
 *           { if (--cnt[a[p]] == 0) cur--; },      // remove element p
 *           { ans[qi] = cur; });                   // record query qi
 *   Statements may contain commas only inside parentheses.
 *   If adding on the left differs from adding on the right, write the loop by hand.
 *
 * mo_run(...) with function-pointer callbacks also exists. All three run at the
 * same speed in practice (the compiler inlines the callbacks); differences you
 * may measure come from code alignment, not from the call mechanism.
 * ============================================================ */
#ifndef CP_MO_ALGORITHM_H
#define CP_MO_ALGORITHM_H
#include "base.h"
#include "sort.h"

static inline void mo_order(int n, const int *L, const int *R, int q, int *order) {
    int block = 1;
    if (q > 0) { block = (int)(n / sqrt((double)q)); if (block < 1) block = 1; }
    /* key = block << 42 | (R or reversed R) << 21 | index   (n, q < 2^21) */
    long long *key = (long long *)malloc(sizeof(long long) * (size_t)(q > 0 ? q : 1));
    for (int i = 0; i < q; i++) {
        long long b = L[i] / block;
        long long r = (b & 1) ? ((1 << 21) - 1 - R[i]) : R[i];   /* odd blocks: R descending */
        key[i] = (b << 42) | (r << 21) | i;
    }
    sort_long_long(key, q);
    for (int i = 0; i < q; i++) order[i] = (int)(key[i] & ((1 << 21) - 1));
    free(key);
}

#define MO_LOOP(order, q, L, R, qi, p, ADD, REMOVE, ANSWER) do {                  \
        int cl_mo_ = 0, cr_mo_ = 0;                                                \
        for (int t_mo_ = 0; t_mo_ < (q); t_mo_++) {                                \
            int qi = (order)[t_mo_];                                               \
            while (cl_mo_ > (L)[qi]) { int p = --cl_mo_; ADD }                     \
            while (cr_mo_ < (R)[qi]) { int p = cr_mo_++; ADD }                     \
            while (cl_mo_ < (L)[qi]) { int p = cl_mo_++; REMOVE }                  \
            while (cr_mo_ > (R)[qi]) { int p = --cr_mo_; REMOVE }                  \
            ANSWER                                                                 \
        }                                                                          \
    } while (0)

/* callback version: add(i) / remove(i) change the window, answer(qi) records query qi */
static inline void mo_run(int n, const int *L, const int *R, int q,
                          void (*add)(int), void (*remove)(int), void (*answer)(int)) {
    int *order = (int *)malloc(sizeof(int) * (size_t)(q > 0 ? q : 1));
    mo_order(n, L, R, q, order);
    int cl = 0, cr = 0;
    for (int t = 0; t < q; t++) {
        int i = order[t];
        while (cl > L[i]) add(--cl);
        while (cr < R[i]) add(cr++);
        while (cl < L[i]) remove(cl++);
        while (cr > R[i]) remove(--cr);
        answer(i);
    }
    free(order);
}

#endif /* CP_MO_ALGORITHM_H */
