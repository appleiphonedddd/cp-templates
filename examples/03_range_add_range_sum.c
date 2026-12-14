/* Problem type: range add + range sum (lazy segment tree)
 * Input: N Q, the initial array a, then Q lines:
 *   0 l r x   -> a[l..r) += x
 *   1 l r     -> print the sum of a[l..r)
 * For "range assign", "range affine", etc. only S/F and the 5 functions change */
#include "../lib/base.h"
#include "../lib/lazyseg.h"

typedef struct { ll sum, len; } S;
typedef ll F;
static inline S op(S a, S b) { S r; r.sum = a.sum + b.sum; r.len = a.len + b.len; return r; }
static inline S e(void) { S r; r.sum = 0; r.len = 0; return r; }
static inline S mapping(F f, S x) { S r; r.sum = x.sum + f * x.len; r.len = x.len; return r; }
static inline F composition(F f, F g) { return f + g; }
static inline F id(void) { return 0; }
DEFINE_LAZYSEG(Seg, S, F, op, e, mapping, composition, id)

int main(void) {
    int n = read_int(), q = read_int();
    S *init = ALLOC(S, n);
    for (int i = 0; i < n; i++) { init[i].sum = read_ll(); init[i].len = 1; }
    Seg t; Seg_init(&t, n, init);
    while (q--) {
        int typ = read_int(), l = read_int(), r = read_int();
        if (typ == 0) Seg_apply(&t, l, r, read_ll());
        else wl(Seg_prod(&t, l, r).sum);
    }
    flush_out();
    return 0;
}
