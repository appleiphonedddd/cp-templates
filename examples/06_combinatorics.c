/* Problem type: combinatorial counting with many test cases
 * Input: T, then T lines "H W"
 * Output: number of right/down paths from (0,0) to (H-1, W-1) mod 998244353 = C(H+W-2, H-1) */
#include "../lib/base.h"
#include "../lib/math.h"   /* for 1e9+7: #define MOD 1000000007LL before this line */

int main(void) {
    comb_init(2000000);   /* precompute up to the largest possible H+W */
    int T = read_int();
    while (T--) {
        ll h = read_ll(), w = read_ll();
        wl(nCr(h + w - 2, h - 1));
    }
    flush_out();
    return 0;
}
