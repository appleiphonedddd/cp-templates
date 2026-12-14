/* ============================================================
 * str.h — strings: prefix function (KMP), Z-function, KMP search,
 *         Manacher (palindromes), rolling hash (mod 2^61 - 1)
 *
 *   prefix_function(s, n, pi);     // pi[i] = longest proper prefix of s[0..i] that is also its suffix
 *   z_function(s, n, z);           // z[i] = LCP of s and s[i..], z[0] = n
 *   kmp_find(text, n, pat, m, pos) // writes every match position into pos, returns the count
 *   manacher(s, n, d1, d2);        // palindrome radii, see below
 *   is_pal(d1, d2, l, r);          // is s[l, r) a palindrome? O(1)
 *
 *   RHash h; rh_init(&h, s, n);
 *   rh_get(&h, l, r)  // hash of s[l, r); comparable across strings (shared base)
 *
 * Not named string.h to avoid clashing with the standard header.
 * ============================================================ */
#ifndef CP_STR_H
#define CP_STR_H
#include "base.h"

static inline void prefix_function(const char *s, int n, int *pi) {
    if (n == 0) return;
    pi[0] = 0;
    for (int i = 1; i < n; i++) {
        int k = pi[i - 1];
        while (k > 0 && s[i] != s[k]) k = pi[k - 1];
        if (s[i] == s[k]) k++;
        pi[i] = k;
    }
}

static inline void z_function(const char *s, int n, int *z) {
    if (n == 0) return;
    z[0] = n;
    for (int i = 1, l = 0, r = 0; i < n; i++) {
        z[i] = 0;
        if (i < r) z[i] = (r - i < z[i - l]) ? r - i : z[i - l];
        while (i + z[i] < n && s[z[i]] == s[i + z[i]]) z[i]++;
        if (i + z[i] > r) { l = i; r = i + z[i]; }
    }
}

/* all (possibly overlapping) occurrences of pat in text; pos may be NULL to only count */
static inline int kmp_find(const char *text, int n, const char *pat, int m, int *pos) {
    if (m == 0) return 0;
    int *pi = (int *)malloc(sizeof(int) * (size_t)m);
    prefix_function(pat, m, pi);
    int cnt = 0;
    for (int i = 0, k = 0; i < n; i++) {
        while (k > 0 && text[i] != pat[k]) k = pi[k - 1];
        if (text[i] == pat[k]) k++;
        if (k == m) { if (pos) pos[cnt] = i - m + 1; cnt++; k = pi[k - 1]; }
    }
    free(pi);
    return cnt;
}

/* ---------- Manacher, O(n) ----------
 *   d1[i]: odd palindromes centered at i;  longest one is s[i-d1[i]+1 .. i+d1[i]-1], length 2*d1[i]-1
 *   d2[i]: even palindromes centered between i-1 and i; longest is s[i-d2[i] .. i+d2[i]-1], length 2*d2[i]
 */
static inline void manacher(const char *s, int n, int *d1, int *d2) {
    for (int i = 0, l = 0, r = -1; i < n; i++) {
        int k = (i > r) ? 1 : ((d1[l + r - i] < r - i + 1) ? d1[l + r - i] : r - i + 1);
        while (i - k >= 0 && i + k < n && s[i - k] == s[i + k]) k++;
        d1[i] = k;
        if (i + k - 1 > r) { l = i - k + 1; r = i + k - 1; }
    }
    for (int i = 0, l = 0, r = -1; i < n; i++) {
        int k = (i > r) ? 0 : ((d2[l + r - i + 1] < r - i + 1) ? d2[l + r - i + 1] : r - i + 1);
        while (i - k - 1 >= 0 && i + k < n && s[i - k - 1] == s[i + k]) k++;
        d2[i] = k;
        if (i + k - 1 > r) { l = i - k; r = i + k - 1; }
    }
}
/* is s[l, r) a palindrome? (needs the d1/d2 from manacher) */
static inline bool is_pal(const int *d1, const int *d2, int l, int r) {
    int len = r - l;
    if (len <= 1) return true;
    if (len & 1) return d1[(l + r - 1) / 2] >= (len + 1) / 2;
    return d2[(l + r) / 2] >= len / 2;
}
/* longest palindromic substring: writes its start into *start, returns its length */
static inline int longest_pal(const int *d1, const int *d2, int n, int *start) {
    int best = 0; *start = 0;
    for (int i = 0; i < n; i++) {
        if (2 * d1[i] - 1 > best) { best = 2 * d1[i] - 1; *start = i - d1[i] + 1; }
        if (2 * d2[i] > best) { best = 2 * d2[i]; *start = i - d2[i]; }
    }
    return best;
}

/* ---------- rolling hash mod 2^61 - 1 (no __int128 needed, works on 32-bit) ---------- */
#define RH_MOD ((1ULL << 61) - 1)
static inline ull rh_mod_(ull x) {
    ull r = (x >> 61) + (x & RH_MOD);
    return r >= RH_MOD ? r - RH_MOD : r;
}
static inline ull rh_mul(ull a, ull b) {
    const ull M30 = (1ULL << 30) - 1, M31 = (1ULL << 31) - 1;
    ull au = a >> 31, ad = a & M31, bu = b >> 31, bd = b & M31;
    ull mid = ad * bu + au * bd, midu = mid >> 30, midd = mid & M30;
    return rh_mod_(au * bu * 2 + midu + (midd << 31) + ad * bd);
}
static ull rh_base_ = 0;
typedef struct { ull *h, *pw; int n; } RHash;

static inline void rh_init(RHash *r, const char *s, int n) {
    if (rh_base_ == 0) rh_base_ = rng64() % (RH_MOD - 1000) + 500;
    r->n = n;
    r->h = (ull *)malloc(sizeof(ull) * (size_t)(n + 1));
    r->pw = (ull *)malloc(sizeof(ull) * (size_t)(n + 1));
    r->h[0] = 0; r->pw[0] = 1;
    for (int i = 0; i < n; i++) {
        r->h[i + 1] = rh_mod_(rh_mul(r->h[i], rh_base_) + (unsigned char)s[i]);
        r->pw[i + 1] = rh_mul(r->pw[i], rh_base_);
    }
}
static inline ull rh_get(const RHash *r, int l, int rr) {   /* s[l, rr) */
    return rh_mod_(r->h[rr] + RH_MOD * 2 - rh_mul(r->h[l], r->pw[rr - l]));
}
/* concatenation: hash(A + B) = hash(A) * base^|B| + hash(B) */
static inline ull rh_concat(ull ha, ull hb, const RHash *r, int len_b) {
    return rh_mod_(rh_mul(ha, r->pw[len_b]) + hb);
}
/* longest common prefix of s[a..) and t[b..) (binary search + hashing) */
static inline int rh_lcp(const RHash *s, int a, const RHash *t, int b) {
    int lo = 0, hi = (s->n - a < t->n - b) ? s->n - a : t->n - b;
    while (lo < hi) {
        int mid = (lo + hi + 1) / 2;
        if (rh_get(s, a, a + mid) == rh_get(t, b, b + mid)) lo = mid; else hi = mid - 1;
    }
    return lo;
}
static inline void rh_free(RHash *r) { free(r->h); free(r->pw); }

#endif /* CP_STR_H */
