/* ============================================================
 * suffix_array.h — suffix array in O(n) (SA-IS) and LCP array (Kasai, O(n))
 *
 *   int *sa = ALLOC(int, n), *lcp = ALLOC(int, n);
 *   suffix_array(s, n, sa);        // sa[i] = start of the i-th smallest suffix
 *   lcp_array(s, n, sa, lcp);      // lcp[i] = LCP(suffix sa[i], suffix sa[i+1]), i < n-1
 *
 * For integer sequences: suffix_array_int(a, n, m, sa) with values in [0, m)
 * (compress first if the values are large).
 *
 * Algorithm: SA-IS (induced sorting, same approach as AtCoder Library), O(n + m).
 * Short inputs (n < 40) use prefix doubling, which is faster there.
 * Recursion depth of SA-IS is O(log n) (each level at least halves the size).
 *
 * Typical uses:
 *   - number of distinct substrings = n(n+1)/2 - sum(lcp)
 *   - LCP of two arbitrary suffixes = range min of lcp between their ranks
 *     (combine with sparse_table.h)
 *   - longest repeated substring = max(lcp)
 * ============================================================ */
#ifndef CP_SUFFIX_ARRAY_H
#define CP_SUFFIX_ARRAY_H
#include "base.h"

/* prefix doubling with radix sort, O(n log n); values in [0, m) */
static inline void sa_doubling_(const int *s, int n, int m, int *sa) {
    if (n == 0) return;
    if (n == 1) { sa[0] = 0; return; }
    int cm = (m > n ? m : n) + 1;
    int *x = (int *)malloc(sizeof(int) * (size_t)n), *y = (int *)malloc(sizeof(int) * (size_t)n);
    int *c = (int *)calloc((size_t)cm, sizeof(int));
    for (int i = 0; i < n; i++) c[x[i] = s[i]]++;
    for (int i = 1; i < m; i++) c[i] += c[i - 1];
    for (int i = n - 1; i >= 0; i--) sa[--c[x[i]]] = i;
    for (int k = 1;; k <<= 1) {
        int p = 0;
        for (int i = n - k; i < n; i++) y[p++] = i;                 /* no second key: smallest */
        for (int i = 0; i < n; i++) if (sa[i] >= k) y[p++] = sa[i] - k;
        memset(c, 0, sizeof(int) * (size_t)m);
        for (int i = 0; i < n; i++) c[x[i]]++;
        for (int i = 1; i < m; i++) c[i] += c[i - 1];
        for (int i = n - 1; i >= 0; i--) sa[--c[x[y[i]]]] = y[i];
        int *t = x; x = y; y = t;                                    /* y = old ranks */
        p = 1; x[sa[0]] = 0;
        for (int i = 1; i < n; i++) {
            int a = sa[i - 1], b = sa[i];
            int ra = a + k < n ? y[a + k] : -1, rb = b + k < n ? y[b + k] : -1;
            x[b] = (y[a] == y[b] && ra == rb) ? p - 1 : p++;
        }
        if (p >= n) break;
        m = p;
    }
    free(x); free(y); free(c);
}

/* induced sorting step of SA-IS */
static inline void sa_induce_(const int *s, int n, int upper, const char *ls, const int *sum_s, const int *sum_l,
                              const int *lms, int m, int *sa, int *buf) {
    for (int i = 0; i < n; i++) sa[i] = -1;
    memcpy(buf, sum_s, sizeof(int) * (size_t)(upper + 1));
    for (int i = 0; i < m; i++) { int d = lms[i]; if (d == n) continue; sa[buf[s[d]]++] = d; }
    memcpy(buf, sum_l, sizeof(int) * (size_t)(upper + 1));
    sa[buf[s[n - 1]]++] = n - 1;
    for (int i = 0; i < n; i++) {
        int v = sa[i];
        if (v >= 1 && !ls[v - 1]) sa[buf[s[v - 1]]++] = v - 1;
    }
    memcpy(buf, sum_l, sizeof(int) * (size_t)(upper + 1));
    for (int i = n - 1; i >= 0; i--) {
        int v = sa[i];
        if (v >= 1 && ls[v - 1]) sa[--buf[s[v - 1] + 1]] = v - 1;
    }
}
/* SA-IS; values of s in [0, upper] */
static void sa_is_(const int *s, int n, int upper, int *sa) {
    if (n == 0) return;
    if (n == 1) { sa[0] = 0; return; }
    if (n == 2) { if (s[0] < s[1]) { sa[0] = 0; sa[1] = 1; } else { sa[0] = 1; sa[1] = 0; } return; }
    if (n < 40) { sa_doubling_(s, n, upper + 1, sa); return; }

    char *ls = (char *)calloc((size_t)n, 1);
    for (int i = n - 2; i >= 0; i--) ls[i] = (s[i] == s[i + 1]) ? ls[i + 1] : (s[i] < s[i + 1]);
    int *sum_l = (int *)calloc((size_t)upper + 2, sizeof(int)), *sum_s = (int *)calloc((size_t)upper + 2, sizeof(int));
    for (int i = 0; i < n; i++) { if (!ls[i]) sum_s[s[i]]++; else sum_l[s[i] + 1]++; }
    for (int i = 0; i <= upper; i++) { sum_s[i] += sum_l[i]; if (i < upper) sum_l[i + 1] += sum_s[i]; }

    int *lms_map = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    for (int i = 0; i <= n; i++) lms_map[i] = -1;
    int m = 0;
    for (int i = 1; i < n; i++) if (!ls[i - 1] && ls[i]) lms_map[i] = m++;
    int *lms = (int *)malloc(sizeof(int) * (size_t)(m + 1));
    for (int i = 1, k = 0; i < n; i++) if (!ls[i - 1] && ls[i]) lms[k++] = i;
    int *buf = (int *)malloc(sizeof(int) * (size_t)(upper + 2));

    sa_induce_(s, n, upper, ls, sum_s, sum_l, lms, m, sa, buf);

    if (m) {
        int *sorted = (int *)malloc(sizeof(int) * (size_t)m);
        for (int i = 0, k = 0; i < n; i++) if (lms_map[sa[i]] != -1) sorted[k++] = sa[i];
        int *rec_s = (int *)malloc(sizeof(int) * (size_t)m);
        int rec_upper = 0;
        rec_s[lms_map[sorted[0]]] = 0;
        for (int i = 1; i < m; i++) {
            int l = sorted[i - 1], r = sorted[i];
            int end_l = (lms_map[l] + 1 < m) ? lms[lms_map[l] + 1] : n;
            int end_r = (lms_map[r] + 1 < m) ? lms[lms_map[r] + 1] : n;
            bool same = true;
            if (end_l - l != end_r - r) same = false;
            else {
                while (l < end_l && s[l] == s[r]) { l++; r++; }
                if (l == n || s[l] != s[r]) same = false;
            }
            if (!same) rec_upper++;
            rec_s[lms_map[sorted[i]]] = rec_upper;
        }
        int *rec_sa = (int *)malloc(sizeof(int) * (size_t)m);
        sa_is_(rec_s, m, rec_upper, rec_sa);
        for (int i = 0; i < m; i++) sorted[i] = lms[rec_sa[i]];
        sa_induce_(s, n, upper, ls, sum_s, sum_l, sorted, m, sa, buf);
        free(sorted); free(rec_s); free(rec_sa);
    }
    free(ls); free(sum_l); free(sum_s); free(lms_map); free(lms); free(buf);
}

static inline void suffix_array_int(const int *s, int n, int m, int *sa) { sa_is_(s, n, m - 1, sa); }
static inline void suffix_array(const char *s, int n, int *sa) {
    int *a = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    for (int i = 0; i < n; i++) a[i] = (unsigned char)s[i];
    sa_is_(a, n, 255, sa);
    free(a);
}
/* Kasai: lcp[i] for 0 <= i < n-1; works for char strings */
static inline void lcp_array(const char *s, int n, const int *sa, int *lcp) {
    int *rk = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    for (int i = 0; i < n; i++) rk[sa[i]] = i;
    for (int i = 0, h = 0; i < n; i++) {
        if (h > 0) h--;
        if (rk[i] == 0) { h = 0; continue; }
        int j = sa[rk[i] - 1];
        while (i + h < n && j + h < n && s[i + h] == s[j + h]) h++;
        lcp[rk[i] - 1] = h;
    }
    free(rk);
}

#endif /* CP_SUFFIX_ARRAY_H */
