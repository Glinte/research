"""Check the two unmarked length lists and sparse single-hit observation."""

import argparse
from collections import Counter
from pathlib import Path
from runpy import run_path

from rank_wait_positive import reference

receive = run_path(str(Path(__file__).with_name("rank-flux-tokens.py")))["receive"]


def mark(q, b, after, hits):
    return q and b == 1 and after > 0 and (after != 1 or hits != 1)


def decode(b, a, after, hits, extra, next_q):
    if b > 1:
        return True
    if not a:
        return False
    if not after:
        return hits > 1
    if after == hits == 1:
        return next_q
    return extra


def check(n):
    columns = reference["inverse_columns"](n)
    counts = Counter()
    for site in range(1, n):
        raw, _, actual = receive(*columns[site-1:site+2])
        size = len(raw)
        marks = []
        for i, t in enumerate(raw):
            j = (i+1) % size
            a = actual[i][0]
            m = a+t.b
            assert t.gap-raw[-i].gap == a-actual[i-1][0]
            assert m-a == t.b
            marks.append(mark(t.q, t.b, actual[j][0], raw[j].b))
            counts["episodes"] += 1
            counts["single_q"] += t.q and t.b == 1
            counts["marks"] += marks[-1]
            counts["all_q"] += t.q
        # A true right boundary bit suffices, even for a run straddling the cut.
        q = raw[0].q
        for i in reversed(range(size)):
            t = raw[i]
            j = (i+1) % size
            q = decode(t.b, actual[i][0], actual[j][0], raw[j].b, marks[i], q)
            assert q == t.q
        w = raw[-1].w
        for i, t in enumerate(raw):
            w = decode(raw[-1-i].b, actual[i][0], actual[i-1][0],
                       raw[-i].b, marks[-1-i], w)
            assert w == t.w
            assert (w if actual[i][0] else t.b > 1) == t.q
    return n, *(counts[x] for x in FIELDS)


FIELDS = ["episodes", "all_q", "single_q", "marks"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n", *FIELDS)
    for width in args.widths or range(2, 37):
        print(*check(width), flush=True)
