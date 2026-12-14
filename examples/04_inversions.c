/* Problem type: counting inversions (coordinate compression + Fenwick tree)
 * Input: N, then N numbers (may be huge or negative)
 * Output: number of pairs i < j with a[i] > a[j] */
#include "../lib/base.h"
#include "../lib/sort.h"
#include "../lib/fenwick.h"

int main(void) {
    int n = read_int();
    ll *a = ALLOC(ll, n);
    read_arr_ll(a, n);
    int k = compress_ll(a, n, NULL);       /* a[i] becomes 0..k-1 */
    BIT b; bit_init(&b, k);
    ll ans = 0;
    for (int i = 0; i < n; i++) {
        ans += i - bit_sum(&b, (int)a[i] + 1);   /* earlier elements greater than a[i] */
        bit_add(&b, (int)a[i], 1);
    }
    wl(ans);
    flush_out();
    return 0;
}
