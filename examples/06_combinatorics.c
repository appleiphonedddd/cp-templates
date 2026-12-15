/* Problem type: combinatorial counting with many test cases
 * Input: T, then T lines "H W"
 * Output: number of right/down paths from (0,0) to (H-1, W-1) mod 998244353 = C(H+W-2, H-1) */
#include "../lib/base.h"
#include "../lib/number_theory.h"   /* for 1e9+7: #define MOD 1000000007LL before this line */

int main(void) {
    combination_init(2000000);   /* precompute up to the largest possible H+W */
    int T = read_int();
    while (T--) {
        long long h = read_long_long(), w = read_long_long();
        print_line(binomial(h + w - 2, h - 1));
    }
    flush_output();
    return 0;
}
