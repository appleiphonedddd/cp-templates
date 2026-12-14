/* Problem type: polynomial multiplication mod 998244353 (Library Checker "Convolution")
 * Input: N M, then a_0 .. a_{N-1}, then b_0 .. b_{M-1}
 * Output: c_0 .. c_{N+M-2} where c_k = sum a_i * b_{k-i} mod 998244353 */
#include "../lib/base.h"
#include "../lib/ntt.h"

int main(void) {
    int n = read_int(), m = read_int();
    ll *a = ALLOC(ll, n), *b = ALLOC(ll, m), *c = ALLOC(ll, n + m);
    read_arr_ll(a, n);
    read_arr_ll(b, m);
    convolution(a, n, b, m, c);
    write_arr_ll(c, n + m - 1);
    flush_out();
    return 0;
}
