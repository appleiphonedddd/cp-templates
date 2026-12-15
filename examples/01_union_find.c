/* Problem type: dynamic connectivity (Library Checker "Unionfind")
 * Input: N Q, then Q lines "t u v"; t=0 merges u and v, t=1 asks if they are connected (print 1/0) */
#include "../lib/base.h"
#include "../lib/union_find.h"

int main(void) {
    int n = read_int(), q = read_int();
    UnionFind d; union_find_init(&d, n);
    while (q--) {
        int t = read_int(), u = read_int(), v = read_int();
        if (t == 0) union_find_unite(&d, u, v);
        else print_line(union_find_same(&d, u, v));
    }
    flush_output();
    return 0;
}
