/* Problem type: count occurrences of many patterns in one text (Aho-Corasick)
 * Input: text S, then N, then N patterns (lowercase letters)
 * Output: for each pattern, how many times it occurs in S (overlaps count) */
#include "../lib/base.h"
#include "../lib/aho_corasick.h"

static char text[1000005], pat[1000005];

int main(void) {
    int n = read_string(text);
    int k = read_int();
    AhoCorasick ac; aho_corasick_init(&ac);
    for (int i = 0; i < k; i++) { int len = read_string(pat); aho_corasick_add(&ac, pat, len); }
    aho_corasick_build(&ac);
    long long *cnt = NEW_ARRAY(long long, k);
    aho_corasick_count_each(&ac, text, n, cnt);
    for (int i = 0; i < k; i++) print_line(cnt[i]);
    flush_output();
    return 0;
}
