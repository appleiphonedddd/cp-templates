/* Problem type: count occurrences of many patterns in one text (Aho-Corasick)
 * Input: text S, then N, then N patterns (lowercase letters)
 * Output: for each pattern, how many times it occurs in S (overlaps count) */
#include "../lib/base.h"
#include "../lib/aho_corasick.h"

static char text[1000005], pat[1000005];

int main(void) {
    int n = read_str(text);
    int k = read_int();
    AhoCorasick ac; ac_init(&ac);
    for (int i = 0; i < k; i++) { int len = read_str(pat); ac_add(&ac, pat, len); }
    ac_build(&ac);
    ll *cnt = ALLOC(ll, k);
    ac_count_each(&ac, text, n, cnt);
    for (int i = 0; i < k; i++) wl(cnt[i]);
    flush_out();
    return 0;
}
