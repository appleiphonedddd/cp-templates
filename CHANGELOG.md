# Changelog

## 2026-12-15: no abbreviations

Every abbreviation in the library was replaced by the full name, so solutions read like ordinary C.
Algorithm names that are used as names (LCA, HLD, SCC, KMP, BFS, gcd) and `MOD` were kept.
Fast input / output is unchanged (still not mixable with `printf`). Behaviour and speed are
unchanged: on 13 large inputs the old and new versions produce byte-identical output.
Bundled files are about 10% larger because of the longer names (examples: 8–28 KB with `--strip`).

### Files

| Old | New |
|---|---|
| `vec.h` | `vector.h` |
| `dsu.h` | `union_find.h` |
| `fenwick.h` | `fenwick_tree.h` |
| `segtree.h` | `segment_tree.h` |
| `lazyseg.h` | `lazy_segment_tree.h` |
| `wavelet.h` | `wavelet_matrix.h` |
| `pseg.h` | `persistent_segment_tree.h` |
| `mo.h` | `mo_algorithm.h` |
| `maxflow.h` | `max_flow.h` |
| `mcf.h` | `min_cost_flow.h` |
| `bipartite.h` | `bipartite_matching.h` |
| `math.h` | `number_theory.h` |
| `kitamasa.h` | `linear_recurrence.h` |
| `ntt.h` | `convolution.h` |
| `geometry_f.h` | `geometry_real.h` |
| `str.h` | `string_algorithms.h` |

### Types and macros

| Old | New |
|---|---|
| `ll`, `ull` | `long long`, `unsigned long long` |
| `REP(i, n)`, `FOR(i, a, b)`, `RFOR(i, a, b)` | removed: write `for` loops |
| `ALLOC(T, n)` | `NEW_ARRAY(T, n)` |
| `NEW(T, n)` | `PER_TEST_ARRAY(T, n)` |
| `INF_LL`, `INF_INT` | `LONG_LONG_INFINITY`, `INT_INFINITY` |
| `MOD1`, `MOD2` | `MOD_998244353`, `MOD_1000000007` |
| `dbg(...)` | `debug_print(...)` |
| `DEFINE_VEC`, `DEFINE_SEGTREE`, `DEFINE_SEGTREE_SEARCH`, `DEFINE_LAZYSEG` | `DEFINE_VECTOR`, `DEFINE_SEGMENT_TREE`, `DEFINE_SEGMENT_TREE_SEARCH`, `DEFINE_LAZY_SEGMENT_TREE` |
| `BSEARCH_LAST_TRUE`, `BSEARCH_FIRST_TRUE` | `BINARY_SEARCH_LAST_TRUE`, `BINARY_SEARCH_FIRST_TRUE` |
| `EACH(k, g, v)` | `FOR_EACH_EDGE(k, g, v)` |
| `MAT(M, i, j)` | `MATRIX_AT(M, i, j)` |
| `DX4`, `DY4`, `DX8`, `DY8` | `DELTA_X4`, `DELTA_Y4`, `DELTA_X8`, `DELTA_Y8` |
| `HLD_MAX_SEGS`, `HM_MAX_LOAD`, `XT_BITS` | `HLD_MAX_SEGMENTS`, `HASHMAP_MAX_LOAD_PERCENT`, `XOR_TRIE_BITS` |
| `TRIE_SIGMA`, `TRIE_BASE`, `AC_SIGMA`, `AC_BASE` | `TRIE_ALPHABET_SIZE`, `TRIE_FIRST_CHAR`, `AHO_CORASICK_ALPHABET_SIZE`, `AHO_CORASICK_FIRST_CHAR` |
| `EPS_F`, `RH_MOD` | `REAL_EPSILON`, `ROLLING_HASH_MOD` |
| `BIT`, `DSU`, `Mat`, `PSeg`, `Pt`, `PtF`, `RHash`, `CTrie`, `BiMatch`, `Wavelet` | `FenwickTree`, `UnionFind`, `Matrix`, `PersistentSegmentTree`, `Point`, `RealPoint`, `RollingHash`, `CompactTrie`, `BipartiteMatching`, `WaveletMatrix` |
| `VecLL`, `MinHeapLL`, `MaxHeapLL`, `HeapDV`, `DV` (`d`, `v`) | `VecLongLong`, `MinHeapLongLong`, `MaxHeapLongLong`, `HeapDistanceVertex`, `DistanceVertex` (`distance`, `vertex`) |
| `SparseMin`, `SparseMax`, `SparseMinInt`, `SparseMaxInt` | `SparseTableMin`, `SparseTableMax`, `SparseTableMinInt`, `SparseTableMaxInt` |

### Input / output and helpers (`base.h`)

| Old | New |
|---|---|
| `read_ll`, `read_str`, `read_arr_ll`, `read_arr_int` | `read_long_long`, `read_string`, `read_array_long_long`, `read_array_int` |
| `wl(x)`, `ws(x)` | `print_line(x)`, `print_with_space(x)` |
| `write_ll`, `write_char`, `write_str`, `write_double`, `write_arr_ll` | `print_long_long`, `print_char`, `print_string`, `print_double`, `print_array_long_long` |
| `yes()`, `no()`, `flush_out()` | `print_yes()`, `print_no()`, `flush_output()` |
| `min_ll`, `max_ll`, `abs_ll`, `swap_ll` | `minimum`, `maximum`, `absolute_value`, `swap_long_long` |
| `chmin`, `chmax` | `update_min`, `update_max` |
| `rng64`, `rng_range` | `random_64bit`, `random_range` |

### Modules

| Old | New |
|---|---|
| `sort_ll`, `lower_bound_ll`, `upper_bound_ll`, `unique_ll`, `compress_ll`, `count_ll`, `reverse_ll` | `sort_long_long`, `lower_bound_long_long`, ... (same pattern) |
| `cmp_ll`, `cmp_ll_desc`, `cmp_int`, `cmp_int_desc` | `compare_long_long`, `compare_long_long_descending`, `compare_int`, `compare_int_descending` |
| `bsearch_last_true`, `bsearch_first_true` | `binary_search_last_true`, `binary_search_first_true` |
| segment trees: `Name_prod`, `Name_all` | `Name_query`, `Name_query_all` |
| `bit_init`, `bit_add`, `bit_sum`, `bit_range`, `bit_lower_bound` | `fenwick_init`, `fenwick_add`, `fenwick_prefix_sum`, `fenwick_range_sum`, `fenwick_lower_bound` |
| `dsu_init`, `dsu_find`, `dsu_unite`, `dsu_same`, `dsu_size`, `d.comps` | `union_find_init`, `union_find_root`, `union_find_unite`, `union_find_same`, `union_find_size`, `d.components` |
| `hm_init`, `hm_ref`, `hm_find`, `hm_get`, `hm_set`, `hm_erase`, ... | `hashmap_init`, `hashmap_at`, `hashmap_find`, `hashmap_get`, `hashmap_set`, `hashmap_erase`, ... |
| `wm_kth`, `wm_kth_largest`, `wm_count_less`, `wm_range_freq`, `wm_prev_value`, `wm_next_value` | `wavelet_kth_smallest`, `wavelet_kth_largest`, `wavelet_count_less`, `wavelet_range_count`, `wavelet_previous_value`, `wavelet_next_value` |
| `pseg_init`, `pseg_add`, `pseg_sum`, `pseg_get`, `pseg_kth` | `persistent_tree_init`, `persistent_tree_add`, `persistent_tree_sum`, `persistent_tree_get`, `persistent_tree_kth` |
| `Edge.w`, `Graph.w`, `Graph.eid` | `Edge.weight`, `Graph.weight`, `Graph.edge_id` |
| `graph_deg`, `bfs_multi`, `bfs01`, `topo_sort` | `graph_degree`, `bfs_multi_source`, `zero_one_bfs`, `topological_sort` |
| `tree_dists`, `lca_dist`, `lca_wdist`, `path_kth`, `wdepth` | `tree_distances`, `lca_distance`, `lca_weighted_distance`, `path_kth_vertex`, `weighted_depth` |
| `hld_dist`, `hld_wdist`, `hld_path_kth`, `h.pos`, `h.at` | `hld_distance`, `hld_weighted_distance`, `hld_path_kth_vertex`, `h.position`, `h.vertex_at` |
| `scc(&g, comp)` | `strongly_connected_components(&g, comp)` |
| `ts_init`, `ts_add_clause`, `ts_set`, `ts_solve`, `ts.ans` | `two_sat_init`, `two_sat_add_clause`, `two_sat_force`, `two_sat_solve`, `ts.answer` |
| `mf_init`, `mf_add_edge`, `mf_flow`, `mf_edge_flow`, `mf_min_cut` | `max_flow_init`, `max_flow_add_edge`, `max_flow_solve`, `max_flow_edge_flow`, `max_flow_min_cut` |
| `mcf_init`, `mcf_add_edge`, `mcf_flow`, `mcf_edge_flow` | `min_cost_flow_init`, `min_cost_flow_add_edge`, `min_cost_flow_solve`, `min_cost_flow_edge_flow` |
| `bm_init`, `bm_add_edge`, `bm_solve`, `match_l`, `match_r` | `bipartite_init`, `bipartite_add_edge`, `bipartite_solve`, `match_left`, `match_right` |
| `gcd_ll`, `lcm_ll`, `ext_gcd`, `isqrt_ll`, `is_prime_ll`, `factorize_ll` | `gcd`, `lcm`, `extended_gcd`, `integer_sqrt`, `is_prime`, `factorize` |
| `mod_norm`, `mod_inv`, `mod_sub`, `mod_mul`, `mul_mod64`, `pow_mod64` | `mod_normalize`, `mod_inverse`, `mod_subtract`, `mod_multiply`, `mod_multiply_64bit`, `mod_pow_64bit` |
| `comb_init`, `fact`, `inv_fact`, `nCr`, `nPr`, `nHr` | `combination_init`, `factorial`, `inverse_factorial`, `binomial`, `permutations`, `combinations_with_repetition` |
| `spf`, `prime_cnt` | `smallest_prime_factor`, `prime_count` |
| `mat_new`, `mat_mul`, `mat_pow`, `mat_pow_vec`, ... | `matrix_new`, `matrix_multiply`, `matrix_power`, `matrix_power_vector`, ... |
| `convolution_anymod`, `convolution_ll` | `convolution_any_mod`, `convolution_exact` |
| `pt`, `pt_add`, `pt_sub`, `pt_eq`, `cross3`, `dist2`, `ccw`, `seg_intersect`, `polygon_area2` | `make_point`, `point_add`, `point_subtract`, `point_equal`, `cross_at`, `distance_squared`, `orientation`, `segments_intersect`, `polygon_area_doubled` |
| `ptf`, `dotf`, `crossf`, `distf`, `projectf`, `circle_circle_intersectionf`, ... | `make_real_point`, `dot_real`, `cross_real`, `distance_real`, `project_real`, `circle_circle_intersection_real`, ... |
| `kmp_find`, `is_pal`, `longest_pal` | `kmp_search`, `is_palindrome`, `longest_palindrome` |
| `rh_init`, `rh_get`, `rh_lcp` | `rolling_hash_init`, `rolling_hash_get`, `rolling_hash_common_prefix` |
| `ctrie_*`, `xt_*`, `xt_kth` | `compact_trie_*`, `xor_trie_*`, `xor_trie_kth_smallest` |
| `ac_init`, `ac_add`, `ac_build`, `ac_count_each`, `ac_count_total` | `aho_corasick_init`, `aho_corasick_add`, `aho_corasick_build`, `aho_corasick_count_each`, `aho_corasick_count_total` |

## 2026-12-14: review-driven update

Changes made in response to a 30-problem review of commit `b248bd6`.

### New modules
- `mcf.h`: min-cost flow (successive shortest paths with potentials; negative costs allowed without negative cycles).
- `wavelet.h`: wavelet matrix: k-th smallest, count less than, range frequency, previous / next value.
- `pseg.h`: persistent segment tree: versions, range sum, online range k-th.
- `aho_corasick.h`: multi-pattern matching, per-pattern counts, automaton for DP.
- `kitamasa.h`: Kitamasa (any prime modulus), Bostan-Mori (d up to 1e5 with NTT), Berlekamp-Massey, `guess_nth_term`.
- `geometry_f.h`: floating-point geometry: projections, distances, line / circle intersections.
- `lca.h` and `hld.h`: split out of `tree.h`, so using only the diameter no longer bundles LCA and HLD (14.7 KB instead of 20.5 KB stripped).

### Additions to existing modules
- `geometry.h`: `convex_hull_all` keeps collinear boundary points (the strict `convex_hull` drops them).
- `math.h`: `floor_sum`, `sieve_primes` (n = 1e8 in 29 MB instead of 405 MB), `count_primes` (pi(1e11) in about 0.25 s).
- `ntt.h`: `convolution_anymod` (any modulus < 2^31, e.g. 1e9+7) and `convolution_ll` (exact integers).
- `graph.h`: `read_edges` reads edges in a guaranteed order.
- `segtree.h`: `max_right_ctx` / `min_left_ctx` pass a context pointer, so predicates need no global variables.

### Fixes
- The `graph.h` header comment showed `make_edge(read_int() - 1, read_int() - 1, ...)`, which can read u and v in either order (C leaves argument evaluation order unspecified). Fixed, and the rule is now documented in `base.h`, `template.c` and the README.
- README claimed every module bundled with `--strip` fit in about 59 KB. That number was stale; it is now 104 KB for all 31 modules, so the README says you cannot include everything at once on Codeforces.
- README claimed zero warnings, but the tests warned under g++ `-Wextra`. Now verified: 0 warnings in 378 builds (21 files × gcc 13, gcc 14, g++ 13, g++ 14, clang, clang++ × -O0/-O2/-O3), and in sanitizer builds. CI now enforces `-Werror`.
- `ZERO_INIT` replaces `{0}` for container structs (no `-Wmissing-field-initializers` in C++).
- Possible `-Wmaybe-uninitialized` in `suffix_array.h`: arrays that gcc cannot prove fully written are now zero-filled.

### Guardrails (only with `-DLOCAL`, no cost in submissions)
- `CP_ASSERT` index / range checks in segment trees, lazy segment trees, Fenwick tree, sparse table, wavelet matrix, persistent segment tree and HLD.
- `arena_reset()` fills released memory with garbage, so stale `NEW()` pointers fail loudly.

### Project
- MIT `LICENSE`, `.gitignore`, GitHub Actions workflow running every test suite on gcc (with ASan / UBSan) and clang.
- 5 new examples (min-cost flow, range k-th smallest, Aho-Corasick, linear recurrence, convex hull with collinear points).
