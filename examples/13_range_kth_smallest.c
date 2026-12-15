/* Problem type: k-th smallest in a range (Library Checker "Range Kth Smallest")
 * Input: N Q, a_0 .. a_{N-1}, then Q lines "l r k"
 * Output: the k-th smallest (0-indexed) value of a[l..r) for each query
 * Compressing first keeps the wavelet matrix small (log N levels instead of log max). */
#include "../lib/base.h"
#include "../lib/sort.h"
#include "../lib/wavelet_matrix.h"

int main(void) {
    int n = read_int(), q = read_int();
    long long *a = NEW_ARRAY(long long, n), *vals = NEW_ARRAY(long long, n);
    read_array_long_long(a, n);
    compress_long_long(a, n, vals);              /* a[i] -> rank, vals[rank] -> original value */
    WaveletMatrix w; wavelet_init(&w, a, n);
    while (q--) {
        int l = read_int(), r = read_int(), k = read_int();
        print_line(vals[wavelet_kth_smallest(&w, l, r, k)]);
    }
    flush_output();
    return 0;
}
