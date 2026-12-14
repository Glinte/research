"""Verify the hidden silent waits, rounded lengths and group corrections."""

import argparse
from collections import Counter
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

from rank_wait_positive import reference

receive = run_path(str(Path(__file__).with_name("rank-flux-tokens.py")))["receive"]
blocks = reference["blocks"]


class Entry(NamedTuple):
    r: int
    b: int
    a: int
    q: bool
    w: bool
    p: bool
    e1: bool

    @property
    def empty(self):
        return self.r-self.a


class Output(NamedTuple):
    z: int  # Z, the gap following the previous Q
    k: int
    m: int
    h: int
    w: bool


def inputs(raw, actual, parity, counts):
    rows = []
    for i, t in enumerate(raw):
        j = (i+1) % len(raw)
        a = actual[i][0]
        e = t.gap-a
        after = raw[j].gap-actual[j][0]
        assert a+after == raw[-1-i].gap
        silent_wait = bool(a and not t.q)
        hide = (silent_wait and e > 1 and after > 1 and
                not (raw[i-1].q and actual[i-1][0]) and
                not (raw[j].q and actual[j][0]) and
                t.gap % 2 == (a+after) % 2 == parity)
        p = bool(a and not hide)
        unit = (e == 1 if p else t.gap == 1)
        assert unit == (e == 1)
        counts["silent"] += silent_wait
        counts["hidden"] += hide
        counts["long"] += hide and t.gap > 5
        counts["unit"] += unit and p and t.gap > 2
        rows.append(Entry(t.gap, t.b, a, t.q, t.w, p, unit))
    return rows


def reduce(rows):
    keep = []
    for i, t in enumerate(rows):
        j = (i+1) % len(rows)
        near = bool(rows[i-1].p and rows[i-1].q)
        remaining = t.q or (not t.p and (near or rows[j].q))
        assert remaining == bool(t.q or t.w or
                                 (not t.a and (near or (rows[j].p and rows[j].q))))
        keep.append(remaining)
    assert keep == keep[::-1]
    result = []
    for group in blocks(list(range(len(rows))), keep):
        last = rows[group[-1]]
        r = last.r+sum(rows[i].r+1 for i in group[:-1])
        result.append(last._replace(r=r, e1=r-last.a == 1))
    for i, t in enumerate(result):
        y = result[i-1]
        assert t.r-result[-i].r == t.a-y.a
        assert t.q == result[-1-i].w
        if not (t.a or y.a):
            assert y.w == t.q
    return result


def outputs(rows):
    """Read each sender Q on the reduced list."""
    z = {}
    for g in blocks(list(range(len(rows))), [t.q or t.w for t in rows]):
        z[g[-1]] = sum(rows[i].empty+1 for i in g)-1
    out = []
    for g in blocks(list(range(len(rows))), [t.q for t in rows]):
        i = g[-1]
        t = rows[i]
        total = sum(rows[j].empty+1 for j in g)-1
        out.append(Output(total, total-z[i], t.b+t.a, rows[-1-i].b, t.w))
    return out


def restore(receiver, sender, parity):
    """Check equations on consecutive receiver groups. Return outgoing codes."""
    starts = [i for i, x in enumerate(receiver) if x.r > 1]
    n = len(receiver)
    assert starts == [i for i, x in enumerate(receiver)
                      if x.p or not receiver[-i].e1]
    assert not n or starts[0] == 0
    assert len(starts) == len(sender)
    codes = []
    sums = []
    for k, i in enumerate(starts):
        end = starts[k+1] if k+1 < len(starts) else n
        first = receiver[i]
        last = receiver[end % n]
        r = end-i
        t = sender[k]
        m = 1-first.p+r+sum(x.b for x in receiver[i:end])
        z = first.r-2+first.p
        assert z+m == t.z+t.m
        assert (2 if m == 3 else m) == (2 if t.m == 3 else t.m)
        assert (z+2-parity)//2 == (t.z+2-parity)//2
        if first.a and not first.p:
            assert r == first.b == 1 and not t.w and t.m == 2
        codes.append((m+z, 2 if m == 3 else m, (z+2-parity)//2, first.p))

        f = first.p and (r > 1 or last.e1)
        a = f*(first.r-1)
        b = (not t.w)*t.z-t.k
        v = f or b > 0
        assert a+b == first.a and v == bool(first.a)
        assert first.r == t.z+2-v
        u = sum(x.r for x in receiver[i+1:end])+last.r
        y = sum(receiver[-1-j].r for j in range(i, end))
        sums.append((u, y, a, b))

        x = receiver[-1-i-v].b-(t.h-1) if r > v else 0
        assert x == (r > 1)*first.p*first.b
        lengths = [x] if first.p and r > 1 else []
        lengths.extend(receiver[-2-j].b for j in range(i+first.p, end-1))
        lengths.append(t.m+v-1-r-sum(lengths))
        assert lengths == [row.b for row in receiver[i:end]]
    for k, (_, _, a, b) in enumerate(sums):
        u, y, prev_a, prev_b = sums[k-1]
        assert u-a+prev_a-y == b-prev_b
    return codes


def recover(rows, codes, parity, counts):
    ids = list(range(len(rows)))
    groups = blocks(ids, [t.q for t in rows])
    clock = {}
    support = [False]*len(rows)
    for group, (d, m, length, v) in zip(groups, codes, strict=True):
        i = group[-1]
        t = rows[i]
        g = sum(rows[j].r+1 for j in group)-1
        assert d-g == t.b
        assert (g-d+m if m > 2 else int(t.p)) == t.a
        clock[i] = d-m+1, length
        support[i] = v if t.a else True
    for i, t in enumerate(rows):
        if not rows[i-1].a:
            assert rows[i-1].w == support[i]
    for record in blocks(ids, [t.a for t in rows]):
        first = record[0]
        if len(record) > 1:
            next_q = next(i for i in record if i in clock)
            assert (clock[next_q][0] <= rows[first].r+2) == rows[first].q
    mandatory = [t.p or rows[i-1].w if not rows[i-1].p else t.p
                 for i, t in enumerate(rows)]
    assert mandatory == [t.q and (t.p or not rows[i-1].p) for i, t in enumerate(rows)]
    for segment in blocks(ids, mandatory):
        i = segment[0]
        d = sum(rows[j].empty+1 for j in segment)
        expected = (d+1-parity)//2
        if rows[i-1].p and not rows[i].p and rows[i].empty % 2 == 0:
            counts["extra"] += rows[i].q
            if d % 2 == 0:
                counts["carry"] += rows[i].q
                expected += rows[i].q*(1-2*parity)
        assert expected == sum(clock[j][1] for j in segment if j in clock)


def check(n, parity):
    columns = reference["inverse_columns"](n)
    counts = Counter()
    reduced = []
    for j in range(1, n+1):
        if j == n:
            rows = []
        else:
            raw, _, actual = receive(*columns[j-1:j+2])
            rows = inputs(raw, actual, parity, counts)
        if j > 1:
            codes = restore(rows, outputs(reduced), parity)
            recover(reduced, codes, parity, counts)
        reduced = reduce(rows)
    return n, parity, *(counts[x] for x in FIELDS)


FIELDS = ["silent", "hidden", "long", "unit", "extra", "carry"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n parity", *FIELDS)
    for width in args.widths or range(2, 37):
        for choice in (0, 1):
            print(*check(width, choice), flush=True)
