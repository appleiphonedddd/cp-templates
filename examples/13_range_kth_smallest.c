/* Problem type: k-th smallest in a range (Library Checker "Range Kth Smallest")
 * Input: N Q, a_0 .. a_{N-1}, then Q lines "l r k"
 * Output: the k-th smallest (0-indexed) value of a[l..r) for each query
 * Compressing first keeps the wavelet matrix small (log N levels instead of log max). */
#include "../lib/base.h"
#include "../lib/sort.h"
#include "../lib/wavelet.h"

int main(void) {
    int n = read_int(), q = read_int();
    ll *a = ALLOC(ll, n), *vals = ALLOC(ll, n);
    read_arr_ll(a, n);
    compress_ll(a, n, vals);              /* a[i] -> rank, vals[rank] -> original value */
    Wavelet w; wm_init(&w, a, n);
    while (q--) {
        int l = read_int(), r = read_int(), k = read_int();
        wl(vals[wm_kth(&w, l, r, k)]);
    }
    flush_out();
    return 0;
}
