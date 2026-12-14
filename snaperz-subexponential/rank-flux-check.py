"""Reconstruct all-width visible predictions from separately marked masks."""

import argparse
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

layers = run_path(str(Path(__file__).with_name("rank-multiple-check.py")))
partition, runs = layers["partition"], layers["runs"]


class Incoming(NamedTuple):
    gap: int
    b: int
    selected: bool
    multiple: bool
    wait: int


def mark(left, site, right):
    """Only this step uses the piles. 4 marks the first tick of a silent wait."""
    result = bytearray(bool(l and s) for l, s in zip(left, site, strict=True))
    for g, e in runs(bytes(map(bool, site))):
        if left[g]:
            continue
        if site[g] == 1 and not right[g]:
            result[g] = 4
        else:
            result[result.index(1, g, e)] = 2+int(right.count(0, g, e) > 1)
    return result


def read(mask):
    hits = list(runs(bytes(0 < x < 4 for x in mask)))
    data = []
    for i, (start, end) in enumerate(hits):
        z = (start-hits[i-1][1]) % len(mask)
        wait = mask.find(4, max(0, start-z), start)
        data.append(Incoming(z, end-start, mask[start] > 1, mask[start] == 3,
                             0 if wait < 0 else start-wait))
    return data


def locate(mask):
    """Identify intervals, initial right support and multiple discharges from C."""
    c = bytes(0 < x < 4 for x in mask)
    groups = []
    for start, end in runs(c):
        if groups and groups[-1][1]+1 == start:
            groups[-1][1] = end
        else:
            groups.append([start, end])
    data = []
    for i, (t, stop) in enumerate(groups):
        k = t-1
        while k >= 0 and mask[k] == 0:
            k -= 1
        u = int(mask[t] > 1 or (k >= 0 and mask[k] == 4))
        g, e = t+u-1, stop+1
        distance = (stop-groups[i-1][1]) % len(c) or len(c)
        data.append(((e-g, distance, u), c.count(0, g, e) > 1))
    return data


def decode(a, c, stats):
    left, right = read(a), locate(c)
    rev = left[::-1]
    flags = [x.multiple for x in left]
    assert flags == flags[::-1]
    assert [flag for _, flag in right] == [
        x.multiple for x in left if x.selected or x.b > 1
    ]
    n = len(left)
    p = [x.selected for x in left]
    q = [x.selected or x.b > 1 for x in left]
    # The reflected zero stretches end at the opposite end of the silent wait.
    j = [x.gap-x.wait+rev[(i+1) % n].wait for i, x in enumerate(rev)]
    marks = [p[i] and not flags[i] and not p[i-1] for i in range(n)]
    if any(flags):
        rflags = [flag for _, flag in right]
        initial = next(row[0] for row, flag in reversed(right) if flag)
        blocks = partition([row for row, _ in right], rflags)
        for ids, block in zip(partition(list(range(n)), flags), blocks, strict=True):
            fwd = [(left[i].gap, left[i].b) for i in ids]
            back = [(j[i], rev[i].b) for i in ids]
            selection = ([left[i].selected for i in ids], [rev[i].selected for i in ids])
            initial, fields, marks[ids[-1]] = layers["decode"](
                fwd, back, block, initial, stats, selection)
            for (prev, i), (gap, offset, length) in zip(pairwise(ids), fields, strict=True):
                assert gap+int(p[i]) <= left[i].gap
                assert length == offset+left[prev].b
    u = [marks[i] if p[i] else q[i] for i in range(n)]
    w = [p[i] or u[(i+1) % n] for i in range(n)]
    assert w == q[::-1]
    # Recover the selected lengths from the intervals located by C.
    offsets = [0]*n
    anchors = [i for i in range(n) if q[i]]
    for k, (i, ((m, dist, _), _)) in enumerate(zip(anchors, right, strict=True)):
        steps = (i-anchors[k-1]) % n or n
        indexes = [(i-t) % n for t in range(steps)]
        g = steps-1+sum(left[t].gap for t in indexes)
        reflected = steps-1+sum(j[t-1] for t in indexes)
        offsets[i] = g-(dist-m)
        assert offsets[i]+left[i].b == m
        assert reflected-(dist-m) == right[k-1][0][0]-left[anchors[k-1]].b
    return [(x.gap-offsets[i]-x.wait, offsets[i]+x.wait, x.b, q[i] or w[i],
             w[i] and not x.selected) for i, x in enumerate(left)]


def check(n):
    rows = layers["reference"]["lap"](n)
    columns = [bytes(v) for v in zip(*rows, strict=True)]+[bytes(len(rows))]
    stats = Counter()
    c = bytes(len(rows))
    for j in range(n-1, 0, -1):
        left, x, u = columns[j-1:j+2]
        a = mark(left, x, u)
        data = decode(a, c, stats)
        expected = list(runs(bytes(map(bool, x))))
        for i, ((g, e), (z, offset, b, visible, large)) in enumerate(
            zip(expected, data, strict=True)
        ):
            assert z == (g-expected[i-1][1]) % len(rows)
            assert offset == left.count(0, g, e) and offset+b == e-g
            assert visible == bool(x[g] > 1 or u[g])
            assert large == bool(x[g] > 1 and left[g])
            stats["episodes"] += 1
            if not visible and offset:
                stats["waits"] += 1
                stats["longest"] = max(stats["longest"], offset)
        c = a
    return [n, len(rows), *(stats[k] for k in FIELDS)]


FIELDS = ["episodes", "waits", "longest", "records", "optional", "absent"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n period", *FIELDS)
    for n in args.widths or range(1, 37):
        print(*check(n))
