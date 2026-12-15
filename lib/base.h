/* ============================================================
 * base.h — foundation for every module: headers, types, macros,
 *          fast I/O, random numbers
 *   - Plain C11. Does not use getchar_unlocked (Codeforces runs on Windows).
 *   - Never print with printf("%lld") (old MinGW breaks it); use print_long_long.
 *   - Also compiles as C++, so on Codeforces you can submit the same file
 *     with the 64-bit G++ compiler for much faster execution.
 * ============================================================ */
#ifndef CP_BASE_H
#define CP_BASE_H

/* Silence clang warnings for library functions a solution does not use
 * (AtCoder also offers a Clang build of C). */
#if defined(__clang__)
#pragma clang diagnostic ignored "-Wunused-function"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdbool.h>
#include <limits.h>
#include <math.h>
#include <time.h>

#if defined(__GNUC__) || defined(__clang__)
#define CP_UNUSED __attribute__((unused))
#else
#define CP_UNUSED
#endif

/* No type abbreviations: write long long and unsigned long long. */

#define LONG_LONG_INFINITY  ((long long)4e18)        /* use LONG_LONG_INFINITY / 2 if you may add two of them */
#define INT_INFINITY ((int)1e9)
#define MOD_998244353 998244353LL
#define MOD_1000000007 1000000007LL

/* NEW_ARRAY(type, n): zero-filled array of n elements (plus one spare slot), from calloc.
 * Same as (type *)calloc(n + 1, sizeof(type)); the cast also makes it valid C++. */
#define NEW_ARRAY(T, n)    ((T *)calloc((size_t)(n) + 1, sizeof(T)))

/* ---------- small helpers (functions, not macros: no double evaluation) ---------- */
static inline long long minimum(long long a, long long b) { return a < b ? a : b; }
static inline long long maximum(long long a, long long b) { return a > b ? a : b; }
static inline long long absolute_value(long long a) { return a < 0 ? -a : a; }
static inline bool update_min(long long *a, long long b) { if (b < *a) { *a = b; return true; } return false; }
static inline bool update_max(long long *a, long long b) { if (b > *a) { *a = b; return true; } return false; }
static inline void swap_long_long(long long *a, long long *b) { long long t = *a; *a = *b; *b = t; }
static inline void swap_int(int *a, int *b) { int t = *a; *a = *b; *b = t; }
/* floor / ceil division that is correct for negative numbers */
static inline long long floor_div(long long a, long long b) { long long q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }
static inline long long ceil_div(long long a, long long b)  { return -floor_div(-a, b); }

/* ---------- debug: prints to stderr only when compiled with -DLOCAL ---------- */
#ifdef LOCAL
#define debug_print(...) (fprintf(stderr, __VA_ARGS__), fflush(stderr))
#else
#define debug_print(...) ((void)0)
#endif

/* ---------- guardrails: checked only with -DLOCAL, free in the submitted program ----------
 * The library uses CP_ASSERT for index / range checks (segment trees, Fenwick
 * tree, sparse table, wavelet matrix, persistent segment tree, HLD). */
#ifdef LOCAL
#define CP_ASSERT(cond, msg) do { if (!(cond)) { fflush(stdout); fprintf(stderr, "\n[CP_ASSERT] %s:%d: %s  (%s)\n", __FILE__, __LINE__, msg, #cond); abort(); } } while (0)
#else
#define CP_ASSERT(cond, msg) ((void)0)
#endif

/* Zero-initialize a struct from DEFINE_VECTOR / DEFINE_HEAP (or any struct)
 * without warnings in both C and C++:   VecInt v = ZERO_INIT;            */
#ifdef __cplusplus
#define ZERO_INIT {}
#else
#define ZERO_INIT {0}
#endif

/* ============================================================
 * Arena allocator for multi-test problems
 *   PER_TEST_ARRAY(T, n)  zero-filled array of n T's (like NEW_ARRAY), from the arena
 *   arena_reset()    frees everything PER_TEST_ARRAY() returned, in O(1); memory is reused
 * template.c calls arena_reset() after every solve(), so per-test arrays made
 * with PER_TEST_ARRAY() never pile up, even with T = 1e5 test cases. Do not keep pointers
 * from PER_TEST_ARRAY() across test cases. Module structures (Graph, segment trees, ...)
 * still use malloc: call their *_free at the end of solve() if T is large.
 * ============================================================ */
typedef struct CpArenaChunk_ { struct CpArenaChunk_ *next; size_t cap, used; } CpArenaChunk_;
static CpArenaChunk_ *cp_arena_head_ = NULL, *cp_arena_cur_ = NULL;

static inline CpArenaChunk_ *cp_arena_chunk_(size_t need) {
    size_t cap = need > ((size_t)1 << 20) ? need : ((size_t)1 << 20);   /* chunks of >= 1 MB */
    CpArenaChunk_ *c = (CpArenaChunk_ *)malloc(sizeof(CpArenaChunk_) + cap + 16);
    if (!c) { fprintf(stderr, "arena: out of memory\n"); exit(1); }
    c->next = NULL; c->cap = cap; c->used = 0;
    return c;
}
static inline void *arena_alloc(size_t bytes) {
    bytes = (bytes + 15) & ~(size_t)15;                                  /* 16-byte alignment */
    if (!cp_arena_head_) cp_arena_head_ = cp_arena_cur_ = cp_arena_chunk_(bytes);
    if (cp_arena_cur_->used + bytes > cp_arena_cur_->cap) {             /* append a new chunk */
        CpArenaChunk_ *c = cp_arena_chunk_(bytes > cp_arena_cur_->cap ? bytes : cp_arena_cur_->cap);
        cp_arena_cur_->next = c; cp_arena_cur_ = c;
    }
    char *base = (char *)(cp_arena_cur_ + 1);
    base += (16 - ((uintptr_t)base & 15)) & 15;
    void *p = base + cp_arena_cur_->used;
    cp_arena_cur_->used += bytes;
    return p;
}
static inline void *arena_calloc(size_t n, size_t sz) { void *p = arena_alloc(n * sz); memset(p, 0, n * sz); return p; }
/* Release everything. If the last test case needed several chunks, they are
 * merged into one block big enough for it, so later test cases allocate nothing
 * new and memory stays bounded by about twice the largest single test case. */
static inline void arena_reset(void) {
    if (!cp_arena_head_) return;
#ifdef LOCAL   /* fill released memory with garbage so stale PER_TEST_ARRAY() pointers fail loudly */
    for (CpArenaChunk_ *c = cp_arena_head_; c; c = c->next) {
        char *base = (char *)(c + 1);
        base += (16 - ((uintptr_t)base & 15)) & 15;
        memset(base, 0xCD, c->used);
    }
#endif
    if (cp_arena_head_->next) {
        size_t total = 0;
        for (CpArenaChunk_ *c = cp_arena_head_, *nx; c; c = nx) { nx = c->next; total += c->cap; free(c); }
        cp_arena_head_ = cp_arena_chunk_(total);
    }
    cp_arena_head_->used = 0;
    cp_arena_cur_ = cp_arena_head_;
}
#define PER_TEST_ARRAY(T, n) ((T *)arena_calloc((size_t)(n) + 1, sizeof(T)))   /* one spare slot, zero-filled */

/* ============================================================
 * Fast input (block reads with fread)
 *
 * !! At most ONE read_* call per function call / expression !!
 * C does not define the order in which function arguments are evaluated:
 *     make_edge(read_int(), read_int(), 0)       // WRONG: u and v may be swapped
 *     printf("%d", read_int() - read_int())      // WRONG: either order
 * Read into variables first. Separate declarators are fine (they are
 * evaluated left to right):
 *     int u = read_int(), v = read_int();        // OK
 *     es[i] = make_edge(u, v, read_long_long());        // OK: only one read in the call
 * ============================================================ */
#define CP_IBUF (1 << 16)
static char cp_ibuf_[CP_IBUF];
static size_t cp_ipos_ = 0, cp_ilen_ = 0;

static inline int read_byte_(void) {
    if (cp_ipos_ == cp_ilen_) {
        cp_ilen_ = fread(cp_ibuf_, 1, CP_IBUF, stdin);
        cp_ipos_ = 0;
        if (cp_ilen_ == 0) return EOF;
    }
    return (unsigned char)cp_ibuf_[cp_ipos_++];
}

static inline long long read_long_long(void) {
    int c = read_byte_();
    while (c != EOF && c != '-' && (c < '0' || c > '9')) c = read_byte_();
    if (c == EOF) return 0;
    bool neg = false;
    if (c == '-') { neg = true; c = read_byte_(); }
    long long x = 0;
    while (c >= '0' && c <= '9') { x = x * 10 + (c - '0'); c = read_byte_(); }
    return neg ? -x : x;
}
static inline int read_int(void) { return (int)read_long_long(); }

/* Read one whitespace-separated token into s (must be large enough).
 * Returns its length, or 0 at EOF. */
static inline int read_string(char *s) {
    int c = read_byte_(), n = 0;
    while (c != EOF && c <= ' ') c = read_byte_();
    while (c != EOF && c > ' ') { s[n++] = (char)c; c = read_byte_(); }
    s[n] = '\0';
    return n;
}
/* Read one non-whitespace character (e.g. '#' / '.' in grid problems) */
static inline char read_char(void) {
    int c = read_byte_();
    while (c != EOF && c <= ' ') c = read_byte_();
    return (char)c;
}
/* Read n numbers into an array (0-indexed) */
static inline void read_array_long_long(long long *a, int n) { for (int i = 0; i < n; i++) a[i] = read_long_long(); }
static inline void read_array_int(int *a, int n) { for (int i = 0; i < n; i++) a[i] = read_int(); }

/* ============================================================
 * Fast output (own buffer). Do NOT mix with printf, or the order breaks;
 * call flush_output() first if you really need printf.
 * ============================================================ */
#define CP_OBUF (1 << 16)
static char cp_obuf_[CP_OBUF];
static size_t cp_opos_ = 0;

static inline void flush_output(void) {
    fwrite(cp_obuf_, 1, cp_opos_, stdout);
    cp_opos_ = 0;
    fflush(stdout);   /* needed for interactive problems, harmless otherwise */
}
static inline void print_char(char c) {
    if (cp_opos_ == CP_OBUF) flush_output();
    cp_obuf_[cp_opos_++] = c;
}
static inline void print_long_long(long long x) {
    if (cp_opos_ + 24 > CP_OBUF) flush_output();
    unsigned long long u = (unsigned long long)x;
    if (x < 0) { cp_obuf_[cp_opos_++] = '-'; u = 0ULL - u; }
    char t[24]; int n = 0;
    do { t[n++] = (char)('0' + u % 10); u /= 10; } while (u);
    while (n) cp_obuf_[cp_opos_++] = t[--n];
}
static inline void print_string(const char *s) { while (*s) print_char(*s++); }
static inline void print_double(double x, int prec) {   /* for the occasional real-valued answer */
    char t[64];
    snprintf(t, sizeof t, "%.*f", prec, x);
    print_string(t);
}
/* print_line(x): number + newline; print_with_space(x): number + space */
static inline void print_line(long long x) { print_long_long(x); print_char('\n'); }
static inline void print_with_space(long long x) { print_long_long(x); print_char(' '); }
static inline void print_yes(void) { print_string("Yes\n"); }   /* AtCoder usually wants Yes/No */
static inline void print_no(void)  { print_string("No\n"); }
static inline void print_array_long_long(const long long *a, int n) {
    for (int i = 0; i < n; i++) { print_long_long(a[i]); print_char(i + 1 == n ? '\n' : ' '); }
    if (n == 0) print_char('\n');
}

/* ============================================================
 * Random numbers (splitmix64): anti-hack hashing, randomized algorithms
 * ============================================================ */
static unsigned long long cp_rng_state_ = 0;
static inline unsigned long long random_64bit(void) {
    if (cp_rng_state_ == 0)
        cp_rng_state_ = (unsigned long long)time(NULL) ^ ((unsigned long long)(uintptr_t)&cp_rng_state_ << 16) ^ (unsigned long long)clock() ^ 0x9E3779B97F4A7C15ULL;
    unsigned long long z = (cp_rng_state_ += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
/* uniform random integer in [lo, hi] */
static inline long long random_range(long long lo, long long hi) { return lo + (long long)(random_64bit() % (unsigned long long)(hi - lo + 1)); }

#endif /* CP_BASE_H */
