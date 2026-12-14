/* ============================================================
 * math.h — number theory / combinatorics
 *   gcd, lcm, fast power, modular inverse, extended Euclid
 *   factorial tables + nCr, linear sieve (smallest prime factor),
 *   factorization, deterministic 64-bit Miller-Rabin, integer sqrt,
 *   primes-only sieve (low memory), prime counting pi(n), floor_sum
 *
 * Sieve memory (pick by what you need):
 *   sieve_init(n)        smallest prime factor of every x <= n: 4n bytes + the prime list
 *                        n = 1e7 -> ~40 MB,  n = 1e8 -> ~405 MB (too much for Codeforces' 256 MB)
 *   sieve_primes(n, &k)  only the list of primes: n/16 bytes + 4 bytes per prime
 *                        n = 1e8 -> ~29 MB in total
 *   count_primes(n)      pi(n) without listing primes, O(n^(3/4)): n = 1e11 in ~0.25 s, 6 MB
 *
 * Note: mod_pow / nCr need a modulus < 2^31 (998244353 and 1e9+7 are fine).
 *       For larger moduli (around 1e18) use mul_mod64 / pow_mod64.
 * The file is named math.h but is included as "lib/math.h", so it does
 * not clash with the standard <math.h>.
 * ============================================================ */
#ifndef CP_MATH_H
#define CP_MATH_H
#include "base.h"

#ifndef MOD
#define MOD MOD1          /* to change it: #define MOD 1000000007LL before the include */
#endif

static inline ll gcd_ll(ll a, ll b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { ll t = a % b; a = b; b = t; }
    return a;
}
static inline ll lcm_ll(ll a, ll b) { return (a == 0 || b == 0) ? 0 : a / gcd_ll(a, b) * b; }

/* finds x, y with a*x + b*y = gcd(a, b); returns the gcd */
static inline ll ext_gcd(ll a, ll b, ll *x, ll *y) {
    ll x0 = 1, y0 = 0, x1 = 0, y1 = 1;
    while (b) {
        ll q = a / b, t;
        t = a - q * b; a = b; b = t;
        t = x0 - q * x1; x0 = x1; x1 = t;
        t = y0 - q * y1; y0 = y1; y1 = t;
    }
    *x = x0; *y = y0;
    return a;
}

static inline ll mod_norm(ll x, ll m) { x %= m; return x < 0 ? x + m : x; }
static inline ll mod_add(ll a, ll b) { a += b; return a >= MOD ? a - MOD : a; }
static inline ll mod_sub(ll a, ll b) { a -= b; return a < 0 ? a + MOD : a; }
static inline ll mod_mul(ll a, ll b) { return a * b % MOD; }

static inline ll mod_pow_m(ll b, ll e, ll m) {
    b = mod_norm(b, m);
    ll r = 1 % m;
    while (e > 0) { if (e & 1) r = r * b % m; b = b * b % m; e >>= 1; }
    return r;
}
static inline ll mod_pow(ll b, ll e) { return mod_pow_m(b, e, MOD); }

/* modular inverse (m need not be prime, only gcd(a, m) = 1); returns -1 if none */
static inline ll mod_inv_m(ll a, ll m) {
    ll x, y;
    if (ext_gcd(mod_norm(a, m), m, &x, &y) != 1) return -1;
    return mod_norm(x, m);
}
static inline ll mod_inv(ll a) { return mod_inv_m(a, MOD); }

/* ---------- 64-bit modular multiplication (modulus up to ~9.2e18) ---------- */
static inline ull mul_mod64(ull a, ull b, ull m) {
#ifdef __SIZEOF_INT128__
    return (ull)((unsigned __int128)a * b % m);
#else   /* Codeforces' 32-bit GCC has no __int128: fall back to doubling (slower but correct) */
    a %= m; b %= m;
    ull r = 0;
    while (b) {
        if (b & 1) { r = (r >= m - a) ? r - (m - a) : r + a; }
        a = (a >= m - a) ? a - (m - a) : a + a;
        b >>= 1;
    }
    return r;
#endif
}
static inline ull pow_mod64(ull b, ull e, ull m) {
    ull r = 1 % m; b %= m;
    while (e) { if (e & 1) r = mul_mod64(r, b, m); b = mul_mod64(b, b, m); e >>= 1; }
    return r;
}

/* ---------- factorial tables / binomials ---------- */
static ll *cp_fact_ = NULL, *cp_ifact_ = NULL;
static int cp_comb_n_ = -1;
static inline void comb_init(int n) {          /* precompute 0..n */
    free(cp_fact_); free(cp_ifact_);
    cp_fact_ = (ll *)malloc(sizeof(ll) * (size_t)(n + 1));
    cp_ifact_ = (ll *)malloc(sizeof(ll) * (size_t)(n + 1));
    cp_fact_[0] = 1;
    for (int i = 1; i <= n; i++) cp_fact_[i] = cp_fact_[i - 1] * i % MOD;
    cp_ifact_[n] = mod_pow(cp_fact_[n], MOD - 2);   /* MOD must be prime */
    for (int i = n; i > 0; i--) cp_ifact_[i - 1] = cp_ifact_[i] * i % MOD;
    cp_comb_n_ = n;
}
static inline ll fact(int n) { return cp_fact_[n]; }
static inline ll inv_fact(int n) { return cp_ifact_[n]; }
static inline ll nCr(ll n, ll r) {
    if (r < 0 || r > n || n < 0) return 0;
    return cp_fact_[n] * cp_ifact_[r] % MOD * cp_ifact_[n - r] % MOD;
}
static inline ll nPr(ll n, ll r) {
    if (r < 0 || r > n || n < 0) return 0;
    return cp_fact_[n] * cp_ifact_[n - r] % MOD;
}
/* combinations with repetition H(n, r) = C(n + r - 1, r) */
static inline ll nHr(ll n, ll r) { if (n == 0 && r == 0) return 1; return nCr(n + r - 1, r); }

/* ---------- linear sieve ---------- */
static int *spf = NULL;       /* spf[x] = smallest prime factor of x (x >= 2) */
static int *primes = NULL;    /* list of primes */
static int prime_cnt = 0;
static inline void sieve_init(int n) {
    free(spf); free(primes);
    spf = (int *)calloc((size_t)n + 1, sizeof(int));
    /* pi(n) < 1.26 n / ln n for n > 1: reserve that much instead of n / 2 */
    size_t cap = n < 100 ? 30 : (size_t)(1.26 * n / log((double)n)) + 16;
    primes = (int *)malloc(sizeof(int) * cap);
    prime_cnt = 0;
    for (int i = 2; i <= n; i++) {
        if (spf[i] == 0) { spf[i] = i; primes[prime_cnt++] = i; }
        for (int j = 0; j < prime_cnt; j++) {
            int p = primes[j];
            if (p > spf[i] || (ll)i * p > n) break;
            spf[i * p] = p;
        }
    }
}
static inline bool is_prime_small(int x) { return x >= 2 && spf[x] == x; }
/* factorize x (x <= sieve limit) via spf into primes p[] and exponents e[];
 * returns the number of distinct primes */
static inline int factorize_small(int x, int *p, int *e) {
    int k = 0;
    while (x > 1) {
        int q = spf[x], c = 0;
        while (x % q == 0) { x /= q; c++; }
        p[k] = q; e[k] = c; k++;
    }
    return k;
}
/* trial-division factorization of any ll (O(sqrt n)); returns the count */
static inline int factorize_ll(ll x, ll *p, int *e) {
    int k = 0;
    for (ll q = 2; q * q <= x; q++) {
        if (x % q) continue;
        int c = 0;
        while (x % q == 0) { x /= q; c++; }
        p[k] = q; e[k] = c; k++;
    }
    if (x > 1) { p[k] = x; e[k] = 1; k++; }
    return k;
}

/* ---------- deterministic Miller-Rabin for 64-bit ---------- */
static inline bool is_prime_ll(ll n) {
    if (n < 2) return false;
    static const ull small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) { if ((ull)n == small[i]) return true; if ((ull)n % small[i] == 0) return false; }
    ull d = (ull)n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        ull x = pow_mod64(small[i], d, (ull)n);
        if (x == 1 || x == (ull)n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; r++) {
            x = mul_mod64(x, x, (ull)n);
            if (x == (ull)n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

/* ---------- primes only, odd-only bit sieve: n/16 bytes ---------- */
/* returns a malloc'd array of all primes <= n and stores their count in *cnt */
static inline int *sieve_primes(int n, int *cnt) {
    *cnt = 0;
    if (n < 2) return (int *)malloc(sizeof(int));
    size_t half = (size_t)n / 2 + 1;                       /* bit i <-> odd number 2i+1 */
    unsigned char *comp = (unsigned char *)calloc(half / 8 + 1, 1);
    for (ll i = 3; i * i <= n; i += 2)
        if (!(comp[(i / 2) >> 3] >> ((i / 2) & 7) & 1))
            for (ll j = i * i; j <= n; j += 2 * i) comp[(j / 2) >> 3] |= (unsigned char)(1 << ((j / 2) & 7));
    size_t cap = n < 100 ? 30 : (size_t)(1.26 * n / log((double)n)) + 16;
    int *ps = (int *)malloc(sizeof(int) * cap);
    ps[(*cnt)++] = 2;
    for (ll i = 3; i <= n; i += 2) if (!(comp[(i / 2) >> 3] >> ((i / 2) & 7) & 1)) ps[(*cnt)++] = (int)i;
    free(comp);
    return ps;
}

/* ---------- pi(n): number of primes <= n (Lucy_Hedgehog), O(n^(3/4)) time, O(sqrt n) memory ---------- */
static inline ll count_primes(ll n) {
    if (n < 2) return 0;
    ll r = 1;
    while ((r + 1) * (r + 1) <= n) r++;                    /* r = floor(sqrt n) */
    ll *lo = (ll *)malloc(sizeof(ll) * (size_t)(r + 2));   /* lo[i] = count for value i */
    ll *hi = (ll *)malloc(sizeof(ll) * (size_t)(r + 2));   /* hi[i] = count for value n / i */
    for (ll i = 1; i <= r; i++) { lo[i] = i - 1; hi[i] = n / i - 1; }
    for (ll p = 2; p <= r; p++) {
        if (lo[p] == lo[p - 1]) continue;                  /* p is not prime */
        ll pc = lo[p - 1], p2 = p * p;
        ll lim = min_ll(r, n / p2);
        for (ll i = 1; i <= lim; i++) {
            ll d = i * p;
            hi[i] -= (d <= r ? hi[d] : lo[n / d]) - pc;
        }
        for (ll v = r; v >= p2; v--) lo[v] -= lo[v / p] - pc;
    }
    ll res = hi[1];
    free(lo); free(hi);
    return res;
}

/* ---------- floor_sum(n, m, a, b) = sum_{i=0}^{n-1} floor((a*i + b) / m) ----------
 * 0 <= n < 2^32, 1 <= m < 2^32, any a, b (as in AtCoder Library). O(log m).
 * Counts lattice points under a line: the standard tool for "sum of floor"
 * and "how many i with (a*i + b) mod m < c" problems. */
static inline ull floor_sum_unsigned_(ull n, ull m, ull a, ull b) {
    ull ans = 0;
    for (;;) {
        if (a >= m) { ans += n * (n - 1) / 2 * (a / m); a %= m; }
        if (b >= m) { ans += n * (b / m); b %= m; }
        ull y_max = a * n + b;
        if (y_max < m) break;
        n = y_max / m;
        b = y_max % m;
        ull t = m; m = a; a = t;
    }
    return ans;
}
static inline ll floor_sum(ll n, ll m, ll a, ll b) {
    ull ans = 0;
    if (a < 0) { ull a2 = (ull)mod_norm(a, m); ans -= (ull)n * (ull)(n - 1) / 2 * ((a2 - (ull)a) / (ull)m); a = (ll)a2; }
    if (b < 0) { ull b2 = (ull)mod_norm(b, m); ans -= (ull)n * ((b2 - (ull)b) / (ull)m); b = (ll)b2; }
    return (ll)(ans + floor_sum_unsigned_((ull)n, (ull)m, (ull)a, (ull)b));
}

/* floor(sqrt(n)) for n >= 0, with no floating-point error */
static inline ll isqrt_ll(ll n) {
    ll r = (ll)sqrtl((long double)n);
    while (r > 0 && r > n / r) r--;
    while ((r + 1) <= n / (r + 1)) r++;
    return r;
}

#endif /* CP_MATH_H */
