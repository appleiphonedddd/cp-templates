/* Problem type: counting inversions (coordinate compression + Fenwick tree)
 * Input: N, then N numbers (may be huge or negative)
 * Output: number of pairs i < j with a[i] > a[j] */
#include "../lib/base.h"
#include "../lib/sort.h"
#include "../lib/fenwick_tree.h"

int main(void) {
    int n = read_int();
    long long *a = NEW_ARRAY(long long, n);
    read_array_long_long(a, n);
    int k = compress_long_long(a, n, NULL);       /* a[i] becomes 0..k-1 */
    FenwickTree b; fenwick_init(&b, k);
    long long ans = 0;
    for (int i = 0; i < n; i++) {
        ans += i - fenwick_prefix_sum(&b, (int)a[i] + 1);   /* earlier elements greater than a[i] */
        fenwick_add(&b, (int)a[i], 1);
    }
    print_line(ans);
    flush_output();
    return 0;
}
