/* Problem type: k-th term of a linear recurrence (Library Checker "Kth term of Linearly Recurrent Sequence")
 * Input: d k, then a_0 .. a_{d-1}, then c_1 .. c_d   with a_i = c_1 a_{i-1} + ... + c_d a_{i-d}
 * Output: a_k mod 998244353      (d up to 1e5, k up to 1e18: Bostan-Mori)
 * For another prime modulus and d up to ~2000, use kitamasa() instead. */
#include "../lib/base.h"
#include "../lib/linear_recurrence.h"

int main(void) {
    int d = read_int();
    long long k = read_long_long();
    long long *a = NEW_ARRAY(long long, d), *c = NEW_ARRAY(long long, d);
    read_array_long_long(a, d);
    read_array_long_long(c, d);
    print_line(bostan_mori(a, c, d, k));
    flush_output();
    return 0;
}
