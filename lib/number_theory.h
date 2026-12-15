/* ============================================================
 * number_theory.h — number theory / combinatorics
 *   gcd, lcm, fast power, modular inverse, extended Euclid
 *   factorial tables + binomial, linear sieve (smallest prime factor),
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
 * Note: mod_pow / binomial need a modulus < 2^31 (998244353 and 1e9+7 are fine).
 *       For larger moduli (around 1e18) use mod_multiply_64bit / mod_pow_64bit.
 * ============================================================ */
#ifndef CP_NUMBER_THEORY_H
#define CP_NUMBER_THEORY_H
#include "base.h"

#ifndef MOD
#define MOD MOD_998244353          /* to change it: #define MOD 1000000007LL before the include */
#endif

static inline long long gcd(long long a, long long b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { long long t = a % b; a = b; b = t; }
    return a;
}
static inline long long lcm(long long a, long long b) { return (a == 0 || b == 0) ? 0 : a / gcd(a, b) * b; }

/* finds x, y with a*x + b*y = gcd(a, b); returns the gcd */
static inline long long extended_gcd(long long a, long long b, long long *x, long long *y) {
    long long x0 = 1, y0 = 0, x1 = 0, y1 = 1;
    while (b) {
        long long q = a / b, t;
        t = a - q * b; a = b; b = t;
        t = x0 - q * x1; x0 = x1; x1 = t;
        t = y0 - q * y1; y0 = y1; y1 = t;
    }
    *x = x0; *y = y0;
    return a;
}

static inline long long mod_normalize(long long x, long long m) { x %= m; return x < 0 ? x + m : x; }
static inline long long mod_add(long long a, long long b) { a += b; return a >= MOD ? a - MOD : a; }
static inline long long mod_subtract(long long a, long long b) { a -= b; return a < 0 ? a + MOD : a; }
static inline long long mod_multiply(long long a, long long b) { return a * b % MOD; }

static inline long long mod_pow_with(long long b, long long e, long long m) {
    b = mod_normalize(b, m);
    long long r = 1 % m;
    while (e > 0) { if (e & 1) r = r * b % m; b = b * b % m; e >>= 1; }
    return r;
}
static inline long long mod_pow(long long b, long long e) { return mod_pow_with(b, e, MOD); }

/* modular inverse (m need not be prime, only gcd(a, m) = 1); returns -1 if none */
static inline long long mod_inverse_with(long long a, long long m) {
    long long x, y;
    if (extended_gcd(mod_normalize(a, m), m, &x, &y) != 1) return -1;
    return mod_normalize(x, m);
}
static inline long long mod_inverse(long long a) { return mod_inverse_with(a, MOD); }

/* ---------- 64-bit modular multiplication (modulus up to ~9.2e18) ---------- */
static inline unsigned long long mod_multiply_64bit(unsigned long long a, unsigned long long b, unsigned long long m) {
#ifdef __SIZEOF_INT128__
    return (unsigned long long)((unsigned __int128)a * b % m);
#else   /* Codeforces' 32-bit GCC has no __int128: fall back to doubling (slower but correct) */
    a %= m; b %= m;
    unsigned long long r = 0;
    while (b) {
        if (b & 1) { r = (r >= m - a) ? r - (m - a) : r + a; }
        a = (a >= m - a) ? a - (m - a) : a + a;
        b >>= 1;
    }
    return r;
#endif
}
static inline unsigned long long mod_pow_64bit(unsigned long long b, unsigned long long e, unsigned long long m) {
    unsigned long long r = 1 % m; b %= m;
    while (e) { if (e & 1) r = mod_multiply_64bit(r, b, m); b = mod_multiply_64bit(b, b, m); e >>= 1; }
    return r;
}

/* ---------- factorial tables / binomials ---------- */
static long long *cp_fact_ = NULL, *cp_ifact_ = NULL;
static int cp_comb_n_ = -1;
static inline void combination_init(int n) {          /* precompute 0..n */
    free(cp_fact_); free(cp_ifact_);
    cp_fact_ = (long long *)malloc(sizeof(long long) * (size_t)(n + 1));
    cp_ifact_ = (long long *)malloc(sizeof(long long) * (size_t)(n + 1));
    cp_fact_[0] = 1;
    for (int i = 1; i <= n; i++) cp_fact_[i] = cp_fact_[i - 1] * i % MOD;
    cp_ifact_[n] = mod_pow(cp_fact_[n], MOD - 2);   /* MOD must be prime */
    for (int i = n; i > 0; i--) cp_ifact_[i - 1] = cp_ifact_[i] * i % MOD;
    cp_comb_n_ = n;
}
static inline long long factorial(int n) { return cp_fact_[n]; }
static inline long long inverse_factorial(int n) { return cp_ifact_[n]; }
static inline long long binomial(long long n, long long r) {
    if (r < 0 || r > n || n < 0) return 0;
    return cp_fact_[n] * cp_ifact_[r] % MOD * cp_ifact_[n - r] % MOD;
}
static inline long long permutations(long long n, long long r) {
    if (r < 0 || r > n || n < 0) return 0;
    return cp_fact_[n] * cp_ifact_[n - r] % MOD;
}
/* combinations with repetition H(n, r) = C(n + r - 1, r) */
static inline long long combinations_with_repetition(long long n, long long r) { if (n == 0 && r == 0) return 1; return binomial(n + r - 1, r); }

/* ---------- linear sieve ---------- */
static int *smallest_prime_factor = NULL;       /* smallest_prime_factor[x] = smallest prime factor of x (x >= 2) */
static int *primes = NULL;    /* list of primes */
static int prime_count = 0;
static inline void sieve_init(int n) {
    free(smallest_prime_factor); free(primes);
    smallest_prime_factor = (int *)calloc((size_t)n + 1, sizeof(int));
    /* pi(n) < 1.26 n / ln n for n > 1: reserve that much instead of n / 2 */
    size_t cap = n < 100 ? 30 : (size_t)(1.26 * n / log((double)n)) + 16;
    primes = (int *)malloc(sizeof(int) * cap);
    prime_count = 0;
    for (int i = 2; i <= n; i++) {
        if (smallest_prime_factor[i] == 0) { smallest_prime_factor[i] = i; primes[prime_count++] = i; }
        for (int j = 0; j < prime_count; j++) {
            int p = primes[j];
            if (p > smallest_prime_factor[i] || (long long)i * p > n) break;
            smallest_prime_factor[i * p] = p;
        }
    }
}
static inline bool is_prime_small(int x) { return x >= 2 && smallest_prime_factor[x] == x; }
/* factorize x (x <= sieve limit) via smallest_prime_factor into primes p[] and exponents e[];
 * returns the number of distinct primes */
static inline int factorize_small(int x, int *p, int *e) {
    int k = 0;
    while (x > 1) {
        int q = smallest_prime_factor[x], c = 0;
        while (x % q == 0) { x /= q; c++; }
        p[k] = q; e[k] = c; k++;
    }
    return k;
}
/* trial-division factorization of any long long (O(sqrt n)); returns the count */
static inline int factorize(long long x, long long *p, int *e) {
    int k = 0;
    for (long long q = 2; q * q <= x; q++) {
        if (x % q) continue;
        int c = 0;
        while (x % q == 0) { x /= q; c++; }
        p[k] = q; e[k] = c; k++;
    }
    if (x > 1) { p[k] = x; e[k] = 1; k++; }
    return k;
}

/* ---------- deterministic Miller-Rabin for 64-bit ---------- */
static inline bool is_prime(long long n) {
    if (n < 2) return false;
    static const unsigned long long small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) { if ((unsigned long long)n == small[i]) return true; if ((unsigned long long)n % small[i] == 0) return false; }
    unsigned long long d = (unsigned long long)n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        unsigned long long x = mod_pow_64bit(small[i], d, (unsigned long long)n);
        if (x == 1 || x == (unsigned long long)n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; r++) {
            x = mod_multiply_64bit(x, x, (unsigned long long)n);
            if (x == (unsigned long long)n - 1) { comp = false; break; }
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
    for (long long i = 3; i * i <= n; i += 2)
        if (!(comp[(i / 2) >> 3] >> ((i / 2) & 7) & 1))
            for (long long j = i * i; j <= n; j += 2 * i) comp[(j / 2) >> 3] |= (unsigned char)(1 << ((j / 2) & 7));
    size_t cap = n < 100 ? 30 : (size_t)(1.26 * n / log((double)n)) + 16;
    int *ps = (int *)malloc(sizeof(int) * cap);
    ps[(*cnt)++] = 2;
    for (long long i = 3; i <= n; i += 2) if (!(comp[(i / 2) >> 3] >> ((i / 2) & 7) & 1)) ps[(*cnt)++] = (int)i;
    free(comp);
    return ps;
}

/* ---------- pi(n): number of primes <= n (Lucy_Hedgehog), O(n^(3/4)) time, O(sqrt n) memory ---------- */
static inline long long count_primes(long long n) {
    if (n < 2) return 0;
    long long r = 1;
    while ((r + 1) * (r + 1) <= n) r++;                    /* r = floor(sqrt n) */
    long long *lo = (long long *)malloc(sizeof(long long) * (size_t)(r + 2));   /* lo[i] = count for value i */
    long long *hi = (long long *)malloc(sizeof(long long) * (size_t)(r + 2));   /* hi[i] = count for value n / i */
    for (long long i = 1; i <= r; i++) { lo[i] = i - 1; hi[i] = n / i - 1; }
    for (long long p = 2; p <= r; p++) {
        if (lo[p] == lo[p - 1]) continue;                  /* p is not prime */
        long long pc = lo[p - 1], p2 = p * p;
        long long lim = minimum(r, n / p2);
        for (long long i = 1; i <= lim; i++) {
            long long d = i * p;
            hi[i] -= (d <= r ? hi[d] : lo[n / d]) - pc;
        }
        for (long long v = r; v >= p2; v--) lo[v] -= lo[v / p] - pc;
    }
    long long res = hi[1];
    free(lo); free(hi);
    return res;
}

/* ---------- floor_sum(n, m, a, b) = sum_{i=0}^{n-1} floor((a*i + b) / m) ----------
 * 0 <= n < 2^32, 1 <= m < 2^32, any a, b (as in AtCoder Library). O(log m).
 * Counts lattice points under a line: the standard tool for "sum of floor"
 * and "how many i with (a*i + b) mod m < c" problems. */
static inline unsigned long long floor_sum_unsigned_(unsigned long long n, unsigned long long m, unsigned long long a, unsigned long long b) {
    unsigned long long ans = 0;
    for (;;) {
        if (a >= m) { ans += n * (n - 1) / 2 * (a / m); a %= m; }
        if (b >= m) { ans += n * (b / m); b %= m; }
        unsigned long long y_max = a * n + b;
        if (y_max < m) break;
        n = y_max / m;
        b = y_max % m;
        unsigned long long t = m; m = a; a = t;
    }
    return ans;
}
static inline long long floor_sum(long long n, long long m, long long a, long long b) {
    unsigned long long ans = 0;
    if (a < 0) { unsigned long long a2 = (unsigned long long)mod_normalize(a, m); ans -= (unsigned long long)n * (unsigned long long)(n - 1) / 2 * ((a2 - (unsigned long long)a) / (unsigned long long)m); a = (long long)a2; }
    if (b < 0) { unsigned long long b2 = (unsigned long long)mod_normalize(b, m); ans -= (unsigned long long)n * ((b2 - (unsigned long long)b) / (unsigned long long)m); b = (long long)b2; }
    return (long long)(ans + floor_sum_unsigned_((unsigned long long)n, (unsigned long long)m, (unsigned long long)a, (unsigned long long)b));
}

/* floor(sqrt(n)) for n >= 0, with no floating-point error */
static inline long long integer_sqrt(long long n) {
    long long r = (long long)sqrtl((long double)n);
    while (r > 0 && r > n / r) r--;
    while ((r + 1) <= n / (r + 1)) r++;
    return r;
}

#endif /* CP_NUMBER_THEORY_H */
