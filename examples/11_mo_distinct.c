/* Problem type: offline "how many distinct values in a[l..r]" (Mo's algorithm)
 * Input: N Q, then a_0 .. a_{N-1}, then Q lines "l r" (0-indexed, inclusive)
 * Output: number of distinct values in each range
 * Template for any Mo problem: only add(), del() and the answer change. */
#include "../lib/base.h"
#include "../lib/sort.h"
#include "../lib/mo.h"

static ll *a;
static int *cnt, cur = 0;
static void add(int i) { if (cnt[a[i]]++ == 0) cur++; }
static void del(int i) { if (--cnt[a[i]] == 0) cur--; }

int main(void) {
    int n = read_int(), q = read_int();
    a = ALLOC(ll, n);
    read_arr_ll(a, n);
    int k = compress_ll(a, n, NULL);          /* values -> 0..k-1 so cnt can be an array */
    cnt = ALLOC(int, k);
    int *L = ALLOC(int, q), *R = ALLOC(int, q), *order = ALLOC(int, q), *ans = ALLOC(int, q);
    for (int i = 0; i < q; i++) { L[i] = read_int(); R[i] = read_int() + 1; }   /* to half-open */
    mo_order(n, L, R, q, order);
    int cl = 0, cr = 0;
    for (int t = 0; t < q; t++) {
        int i = order[t];
        while (cl > L[i]) add(--cl);
        while (cr < R[i]) add(cr++);
        while (cl < L[i]) del(cl++);
        while (cr > R[i]) del(--cr);
        ans[i] = cur;
    }
    for (int i = 0; i < q; i++) wl(ans[i]);
    flush_out();
    return 0;
}
