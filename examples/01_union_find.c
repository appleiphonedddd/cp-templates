/* Problem type: dynamic connectivity (Library Checker "Unionfind")
 * Input: N Q, then Q lines "t u v"; t=0 merges u and v, t=1 asks if they are connected (print 1/0) */
#include "../lib/base.h"
#include "../lib/dsu.h"

int main(void) {
    int n = read_int(), q = read_int();
    DSU d; dsu_init(&d, n);
    while (q--) {
        int t = read_int(), u = read_int(), v = read_int();
        if (t == 0) dsu_unite(&d, u, v);
        else wl(dsu_same(&d, u, v));
    }
    flush_out();
    return 0;
}
