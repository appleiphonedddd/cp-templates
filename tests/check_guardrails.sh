#!/bin/sh
# Checks that the -DLOCAL guardrails fire, and that release builds contain no checks.
# Usage: sh tests/check_guardrails.sh     (from the repository root)
set -e
D=$(mktemp -d); L=$(pwd)/lib; fail=0
cat > $D/seg.c <<C
#include "$L/base.h"
#include "$L/segtree.h"
static inline ll op(ll a, ll b) { return a + b; }
static inline ll e(void) { return 0; }
DEFINE_SEGTREE(S, ll, op, e)
int main(void) { S t; S_init(&t, 5, NULL); wl(S_prod(&t, 2, 6)); flush_out(); return 0; }
C
cat > $D/arena.c <<C
#include "$L/base.h"
int main(void) { ll *a = NEW(ll, 4); a[0] = 42; arena_reset(); wl(a[0]); flush_out(); return 0; }
C
gcc -std=c11 -O2 -DLOCAL $D/seg.c -o $D/seg -lm
if $D/seg >/dev/null 2>$D/err; then echo "FAIL: out-of-range query was not caught"; fail=1; else grep -q CP_ASSERT $D/err && echo "ok: CP_ASSERT catches a bad range with -DLOCAL"; fi
gcc -std=c11 -O2 -DLOCAL $D/arena.c -o $D/arena -lm
if [ "$($D/arena)" = "42" ]; then echo "FAIL: arena memory not poisoned with -DLOCAL"; fail=1; else echo "ok: stale arena pointers read garbage with -DLOCAL"; fi
if gcc -std=c11 -O2 -S -o - $D/seg.c | grep -q CP_ASSERT; then echo "FAIL: release build contains checks"; fail=1; else echo "ok: release build has no checks"; fi
rm -rf $D
exit $fail
