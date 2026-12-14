#!/usr/bin/env python3
"""
Recursively inline every #include "lib/xxx.h" of main.c into one file
that can be pasted straight into an online judge.

Usage:
    python3 bundle.py main.c                # writes submit.c
    python3 bundle.py main.c -o out.c       # choose the output file
    python3 bundle.py main.c --strip        # also drop comments / blank lines (Codeforces limit: 64KB)
    python3 bundle.py main.c --stdout       # print to the terminal (pipe into pbcopy / clip.exe)

Rules:
    - Only quoted includes (#include "...") are inlined; system headers (<...>) are kept, deduplicated
    - Each file is inlined at most once (same effect as include guards)
    - Commented-out lines such as // #include "..." are left alone
"""
import argparse
import os
import re
import sys

INC_LOCAL = re.compile(r'^\s*#\s*include\s*"([^"]+)"')   # may be followed by a comment
INC_SYS = re.compile(r'^\s*#\s*include\s*<([^>]+)>')


def expand(path, seen_files, seen_sys, out):
    path = os.path.normpath(os.path.abspath(path))
    if path in seen_files:
        return
    seen_files.add(path)
    base_dir = os.path.dirname(path)
    with open(path, encoding="utf-8") as f:
        for line in f:
            m = INC_LOCAL.match(line)
            if m:
                target = os.path.join(base_dir, m.group(1))
                if not os.path.exists(target):
                    sys.exit(f"bundle.py: cannot find {m.group(1)} (included from {path})")
                expand(target, seen_files, seen_sys, out)
                continue
            m = INC_SYS.match(line)
            if m:
                if m.group(1) in seen_sys:
                    continue
                seen_sys.add(m.group(1))
            out.append(line if line.endswith("\n") else line + "\n")


def strip_comments(src):
    """Remove C comments and indentation, collapse blank runs (string/char literals are left untouched)."""
    res, i, n = [], 0, len(src)
    while i < n:
        c = src[i]
        if c in "\"'":
            q, j = c, i + 1
            while j < n and src[j] != q:
                j += 2 if src[j] == "\\" else 1
            res.append(src[i:j + 1]); i = j + 1
        elif src.startswith("//", i):
            j = src.find("\n", i)
            i = n if j == -1 else j
        elif src.startswith("/*", i):
            j = src.find("*/", i + 2)
            i = n if j == -1 else j + 2
            res.append(" ")
        elif c in " \t":
            if not res or res[-1] not in " \t\n":   # collapse runs of blanks outside literals
                res.append(" ")
            i += 1
        else:
            res.append(c); i += 1
    lines = [ln.strip() for ln in "".join(res).split("\n")]
    out, blank = [], False
    for ln in lines:
        if ln.strip() == "":
            if not blank:
                out.append("")
            blank = True
        else:
            out.append(ln); blank = False
    return "\n".join(out).strip() + "\n"


def main():
    ap = argparse.ArgumentParser(description="Inline local #includes into a single submittable C file")
    ap.add_argument("src")
    ap.add_argument("-o", "--output", default="submit.c")
    ap.add_argument("--strip", action="store_true", help="strip comments to shrink the file")
    ap.add_argument("--stdout", action="store_true", help="write to stdout")
    args = ap.parse_args()

    out = []
    expand(args.src, set(), set(), out)
    code = "".join(out)
    if args.strip:
        code = strip_comments(code)

    if args.stdout:
        sys.stdout.write(code)
    else:
        with open(args.output, "w", encoding="utf-8", newline="\n") as f:
            f.write(code)
        size = len(code.encode("utf-8"))
        warn = ""
        if size > 65535:
            warn = ("  WARNING: over the Codeforces 64KB limit, include fewer modules" if args.strip
                    else "  WARNING: over the Codeforces 64KB limit, try --strip")
        print(f"wrote {args.output} ({size:,} bytes){warn}", file=sys.stderr)


if __name__ == "__main__":
    main()
