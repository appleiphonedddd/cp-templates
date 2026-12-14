/* Problem type: maximum bipartite matching (Library Checker "Matching on Bipartite Graph")
 * Input: L R M, then M edges "a b" (left a, right b)
 * Output: the matching size K, then K lines "a b" */
#include "../lib/base.h"
#include "../lib/bipartite.h"

int main(void) {
    int nl = read_int(), nr = read_int(), m = read_int();
    BiMatch b; bm_init(&b, nl, nr);
    for (int i = 0; i < m; i++) { int l = read_int(), r = read_int(); bm_add_edge(&b, l, r); }
    wl(bm_solve(&b));
    for (int l = 0; l < nl; l++) if (b.match_l[l] != -1) { ws(l); wl(b.match_l[l]); }
    flush_out();
    return 0;
}
