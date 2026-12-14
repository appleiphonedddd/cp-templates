/* ============================================================
 * hashmap.h — ll -> ll hash map (open addressing + linear probing +
 *             random seed against anti-hash tests)
 *
 *   HashMap m; hm_init(&m, expected_size);
 *   *hm_ref(&m, key) += 1;        // like C++ m[key]++ (inserts 0 first if missing)
 *   ll *p = hm_find(&m, key);     // NULL if missing
 *   hm_contains(&m, key);  hm_erase(&m, key);  m.size
 *   iterate: for (int i = 0; i < m.cap; i++) if (m.used[i]) { m.keys[i], m.vals[i] }
 *
 * Pair keys: pack (x, y) as x * BIG + y or ((ull)x << 32) | (unsigned)y
 * Warning: a pointer returned by hm_ref is invalidated by the next insertion
 *          (it may rehash).
 *
 * Memory vs speed: the table grows when it is HM_MAX_LOAD percent full
 * (default 50). #define HM_MAX_LOAD 75 before the include to use about a third
 * less memory, at the cost of slightly longer probes. Each slot costs 17 bytes.
 * ============================================================ */
#ifndef CP_HASHMAP_H
#define CP_HASHMAP_H
#include "base.h"

#ifndef HM_MAX_LOAD
#define HM_MAX_LOAD 50
#endif

typedef struct {
    ll *keys, *vals;
    unsigned char *used;
    int cap, size;          /* cap is a power of two */
    ull seed;
} HashMap;

static inline ull hm_hash_(ull x, ull seed) {
    x += seed + 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
static inline void hm_alloc_(HashMap *m, int cap) {
    m->cap = cap; m->size = 0;
    m->keys = (ll *)malloc(sizeof(ll) * (size_t)cap);
    m->vals = (ll *)malloc(sizeof(ll) * (size_t)cap);
    m->used = (unsigned char *)calloc((size_t)cap, 1);
}
static inline void hm_init(HashMap *m, int expected) {
    int cap = 16;
    while ((ll)cap * HM_MAX_LOAD < (ll)expected * 100) cap <<= 1;
    hm_alloc_(m, cap);
    m->seed = rng64();
}
static inline int hm_slot_(const HashMap *m, ll key) {   /* slot holding key, or where it would go */
    int mask = m->cap - 1;
    int i = (int)(hm_hash_((ull)key, m->seed) & (ull)mask);
    while (m->used[i] && m->keys[i] != key) i = (i + 1) & mask;
    return i;
}
static inline void hm_rehash_(HashMap *m) {
    HashMap old = *m;
    hm_alloc_(m, old.cap * 2);
    for (int i = 0; i < old.cap; i++) if (old.used[i]) {
        int j = hm_slot_(m, old.keys[i]);
        m->used[j] = 1; m->keys[j] = old.keys[i]; m->vals[j] = old.vals[i]; m->size++;
    }
    free(old.keys); free(old.vals); free(old.used);
}
static inline ll *hm_find(HashMap *m, ll key) {
    int i = hm_slot_(m, key);
    return m->used[i] ? &m->vals[i] : NULL;
}
static inline bool hm_contains(HashMap *m, ll key) { return hm_find(m, key) != NULL; }
static inline ll *hm_ref(HashMap *m, ll key) {
    int i = hm_slot_(m, key);
    if (m->used[i]) return &m->vals[i];
    if ((ll)(m->size + 1) * 100 > (ll)m->cap * HM_MAX_LOAD) { hm_rehash_(m); i = hm_slot_(m, key); }
    m->used[i] = 1; m->keys[i] = key; m->vals[i] = 0; m->size++;
    return &m->vals[i];
}
static inline void hm_set(HashMap *m, ll key, ll val) { *hm_ref(m, key) = val; }
static inline ll hm_get(HashMap *m, ll key, ll dflt) { ll *p = hm_find(m, key); return p ? *p : dflt; }
static inline bool hm_erase(HashMap *m, ll key) {   /* backward-shift deletion, no tombstones */
    int mask = m->cap - 1, i = hm_slot_(m, key);
    if (!m->used[i]) return false;
    int j = i;
    for (;;) {
        j = (j + 1) & mask;
        if (!m->used[j]) break;
        int k = (int)(hm_hash_((ull)m->keys[j], m->seed) & (ull)mask);
        /* move j into the hole at i unless its home k lies cyclically in (i, j] */
        bool in_range = (i <= j) ? (i < k && k <= j) : (i < k || k <= j);
        if (!in_range) { m->keys[i] = m->keys[j]; m->vals[i] = m->vals[j]; i = j; }
    }
    m->used[i] = 0; m->size--;
    return true;
}
static inline void hm_clear(HashMap *m) { memset(m->used, 0, (size_t)m->cap); m->size = 0; }
static inline void hm_free(HashMap *m) { free(m->keys); free(m->vals); free(m->used); m->keys = m->vals = NULL; m->used = NULL; }

#endif /* CP_HASHMAP_H */
