/* ============================================================
 * hashmap.h — long long -> long long hash map (open addressing + linear probing +
 *             random seed against anti-hash tests)
 *
 *   HashMap m; hashmap_init(&m, expected_size);
 *   *hashmap_at(&m, key) += 1;        // like C++ m[key]++ (inserts 0 first if missing)
 *   long long *p = hashmap_find(&m, key);     // NULL if missing
 *   hashmap_contains(&m, key);  hashmap_erase(&m, key);  m.size
 *   iterate: for (int i = 0; i < m.cap; i++) if (m.used[i]) { m.keys[i], m.vals[i] }
 *
 * Pair keys: pack (x, y) as x * BIG + y or ((unsigned long long)x << 32) | (unsigned)y
 * Warning: a pointer returned by hashmap_at is invalidated by the next insertion
 *          (it may rehash).
 *
 * Memory vs speed: the table grows when it is HASHMAP_MAX_LOAD_PERCENT percent full
 * (default 50). #define HASHMAP_MAX_LOAD_PERCENT 75 before the include to use about a third
 * less memory, at the cost of slightly longer probes. Each slot costs 17 bytes.
 * ============================================================ */
#ifndef CP_HASHMAP_H
#define CP_HASHMAP_H
#include "base.h"

#ifndef HASHMAP_MAX_LOAD_PERCENT
#define HASHMAP_MAX_LOAD_PERCENT 50
#endif

typedef struct {
    long long *keys, *vals;
    unsigned char *used;
    int cap, size;          /* cap is a power of two */
    unsigned long long seed;
} HashMap;

static inline unsigned long long hashmap_hash_(unsigned long long x, unsigned long long seed) {
    x += seed + 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
static inline void hashmap_alloc_(HashMap *m, int cap) {
    m->cap = cap; m->size = 0;
    m->keys = (long long *)malloc(sizeof(long long) * (size_t)cap);
    m->vals = (long long *)malloc(sizeof(long long) * (size_t)cap);
    m->used = (unsigned char *)calloc((size_t)cap, 1);
}
static inline void hashmap_init(HashMap *m, int expected) {
    int cap = 16;
    while ((long long)cap * HASHMAP_MAX_LOAD_PERCENT < (long long)expected * 100) cap <<= 1;
    hashmap_alloc_(m, cap);
    m->seed = random_64bit();
}
static inline int hashmap_slot_(const HashMap *m, long long key) {   /* slot holding key, or where it would go */
    int mask = m->cap - 1;
    int i = (int)(hashmap_hash_((unsigned long long)key, m->seed) & (unsigned long long)mask);
    while (m->used[i] && m->keys[i] != key) i = (i + 1) & mask;
    return i;
}
static inline void hashmap_rehash_(HashMap *m) {
    HashMap old = *m;
    hashmap_alloc_(m, old.cap * 2);
    for (int i = 0; i < old.cap; i++) if (old.used[i]) {
        int j = hashmap_slot_(m, old.keys[i]);
        m->used[j] = 1; m->keys[j] = old.keys[i]; m->vals[j] = old.vals[i]; m->size++;
    }
    free(old.keys); free(old.vals); free(old.used);
}
static inline long long *hashmap_find(HashMap *m, long long key) {
    int i = hashmap_slot_(m, key);
    return m->used[i] ? &m->vals[i] : NULL;
}
static inline bool hashmap_contains(HashMap *m, long long key) { return hashmap_find(m, key) != NULL; }
static inline long long *hashmap_at(HashMap *m, long long key) {
    int i = hashmap_slot_(m, key);
    if (m->used[i]) return &m->vals[i];
    if ((long long)(m->size + 1) * 100 > (long long)m->cap * HASHMAP_MAX_LOAD_PERCENT) { hashmap_rehash_(m); i = hashmap_slot_(m, key); }
    m->used[i] = 1; m->keys[i] = key; m->vals[i] = 0; m->size++;
    return &m->vals[i];
}
static inline void hashmap_set(HashMap *m, long long key, long long val) { *hashmap_at(m, key) = val; }
static inline long long hashmap_get(HashMap *m, long long key, long long dflt) { long long *p = hashmap_find(m, key); return p ? *p : dflt; }
static inline bool hashmap_erase(HashMap *m, long long key) {   /* backward-shift deletion, no tombstones */
    int mask = m->cap - 1, i = hashmap_slot_(m, key);
    if (!m->used[i]) return false;
    int j = i;
    for (;;) {
        j = (j + 1) & mask;
        if (!m->used[j]) break;
        int k = (int)(hashmap_hash_((unsigned long long)m->keys[j], m->seed) & (unsigned long long)mask);
        /* move j into the hole at i unless its home k lies cyclically in (i, j] */
        bool in_range = (i <= j) ? (i < k && k <= j) : (i < k || k <= j);
        if (!in_range) { m->keys[i] = m->keys[j]; m->vals[i] = m->vals[j]; i = j; }
    }
    m->used[i] = 0; m->size--;
    return true;
}
static inline void hashmap_clear(HashMap *m) { memset(m->used, 0, (size_t)m->cap); m->size = 0; }
static inline void hashmap_free(HashMap *m) { free(m->keys); free(m->vals); free(m->used); m->keys = m->vals = NULL; m->used = NULL; }

#endif /* CP_HASHMAP_H */
