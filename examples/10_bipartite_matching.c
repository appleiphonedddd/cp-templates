/* Problem type: maximum bipartite matching (Library Checker "Matching on Bipartite Graph")
 * Input: L R M, then M edges "a b" (left a, right b)
 * Output: the matching size K, then K lines "a b" */
#include "../lib/base.h"
#include "../lib/bipartite_matching.h"

int main(void) {
    int nl = read_int(), nr = read_int(), m = read_int();
    BipartiteMatching b; bipartite_init(&b, nl, nr);
    for (int i = 0; i < m; i++) { int l = read_int(), r = read_int(); bipartite_add_edge(&b, l, r); }
    print_line(bipartite_solve(&b));
    for (int l = 0; l < nl; l++) if (b.match_left[l] != -1) { print_with_space(l); print_line(b.match_left[l]); }
    flush_output();
    return 0;
}
