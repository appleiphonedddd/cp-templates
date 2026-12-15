/* Problem type: polynomial multiplication mod 998244353 (Library Checker "Convolution")
 * Input: N M, then a_0 .. a_{N-1}, then b_0 .. b_{M-1}
 * Output: c_0 .. c_{N+M-2} where c_k = sum a_i * b_{k-i} mod 998244353 */
#include "../lib/base.h"
#include "../lib/convolution.h"

int main(void) {
    int n = read_int(), m = read_int();
    long long *a = NEW_ARRAY(long long, n), *b = NEW_ARRAY(long long, m), *c = NEW_ARRAY(long long, n + m);
    read_array_long_long(a, n);
    read_array_long_long(b, m);
    convolution(a, n, b, m, c);
    print_array_long_long(c, n + m - 1);
    flush_output();
    return 0;
}
