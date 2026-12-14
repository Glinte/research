"""Reconstruct selected sole discharges without marking long collision runs."""

import argparse
from collections import Counter
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

flux = run_path(str(Path(__file__).with_name("rank-flux-check.py")))
runs = flux["runs"]
partition = flux["partition"]


class Reading(NamedTuple):
    gap: int
    hits: int
    anchor: bool
    multiple: bool
    wait: int


def reduced(mask):
    result = bytearray(mask)
    for i, j in runs(bytes(0 < x < 4 for x in mask)):
        if j-i > 1 and mask[i] == 2:
            result[i] = 1
    return result


def propagate(data, starts, stats):
    # Keep a remaining positive bit only if the previous drop does not
    # settle it. Use the actual grammar letters only in that case.
    phase = 0
    ordinary = False
    for i, x in enumerate(data):
        if phase is not None:
            assert phase == starts[i]
        if x.multiple:
            if x.gap == 2:
                assert starts[i] == 0
            elif phase is None:
                stats["trials"] += 1
                stats["marked"] += starts[i]
            phase = 0 if x.gap == 2 else 1 if x.b == 1 else None
        elif x.wait:
            phase = 0
        elif x.gap <= 5 and x.gap % 2 == 0:
            phase = 1
        elif x.b == 1 and x.gap > 5:
            if phase is None:
                stats["kept"] += x.selected
                phase = starts[i]
            assert phase == x.selected
            phase = 1 if phase else None
        elif i and x.gap == 1 and (ordinary or data[i-1].b > 1):
            phase = int(data[i-1].b > 1)
        else:
            phase = None
        ordinary = x.b == 1 and not x.selected and not x.wait


def incoming(mask):
    left = [Reading(r.gap, r.b, r.b > 1 or r.selected, r.multiple, r.wait)
            for r in flux["read"](mask)]
    rev = left[::-1]
    back = [r._replace(gap=r.gap-r.wait+rev[(i+1) % len(rev)].wait)
            for i, r in enumerate(rev)]
    return left, back


def first_two_layers(left, back, right, initial, stats):
    # Each list includes the preceding multiple-discharge episode.
    n = len(left)-1
    q = [t for t in range(1, n+1) if left[t].anchor]
    guaranteed = [t for t in range(2, n) if back[t-1].anchor]+[n]
    assert len(back) == len(left)
    assert guaranteed == [t for t in q if t != 1 or n == 1]
    assert [r.wait for r in left] == [r.wait for r in back]
    elapsed = list(accumulate((r.gap+r.hits for r in left[1:]), initial=0))
    times = [elapsed[v]-elapsed[u] for u, v in pairwise([0]+q)]
    assert times == [dist for _, dist, _ in right[1:]]
    r = list(accumulate((x.gap for x in left[1:]), initial=0))
    j = list(accumulate((x.gap for x in back[:-1]), initial=0))
    x = left[-1].hits-left[0].hits+r[-1]
    y = -j[-1]
    z = right[0][0]-right[-1][0]
    assert x+y+z == 0
    end = initial-z
    positions = guaranteed[:]
    if len(times) > len(guaranteed):
        positions.insert(0, 1)
    assert positions == q

    # Put position one at the end of BOTH left vectors, even when
    # there is no corresponding right entry. The right vector pads zero.
    slots = guaranteed if n == 1 else [1]+guaranteed
    xx = [left[t].hits-left[-1].hits-r[-1]+r[t] for t in reversed(slots)]
    yy = [j[-1]-j[t] for t in reversed(slots)]
    zz = [end-m for m, _, _ in reversed(right[1:])]
    missing = n > 1 and 1 not in positions
    if missing:
        zz.append(0)
    assert [a+b+c for a, b, c in zip(xx, yy, zz, strict=True)] == (
        [0]*len(positions)+([1-end] if missing else []))
    m = [initial]+[1]*n
    for t, delta in zip(reversed(positions), zz):
        m[t] = end-delta
    stats["records"] += 1
    stats["missing"] += missing
    stats["positive"] += n > 1 and m[1] > left[1].hits
    return m, times, positions


def third_layer(left, back, m, times, positions):
    x = [v.gap+v.hits-u.hits for u, v in pairwise(left)]
    y = [-t.gap for t in back[:-1]]
    assert [a+b for a, b in zip(x, y, strict=True)] == [b-a for a, b in pairwise(m)]
    gaps = [0]*len(m)
    for (i, j), distance in zip(pairwise([0]+positions), times, strict=True):
        total = distance-sum(m[i+1:j+1])
        for t in range(i+2, j+1):
            gaps[t] = -y[t-1]
        gaps[i+1] = total-sum(gaps[i+2:j+1])
    d = [-j-z for j, z in zip(y, gaps[1:], strict=True)]
    assert min(d) >= 0
    assert [a+r.hits for a, r in zip(d, left)] == m[:-1]
    return d


def anchors(left, back, q, raw):
    # With all Q positions known, use endpoint distances measured on C.
    offsets = [0]*len(left)
    for k, (i, (m, distance)) in enumerate(zip(q, raw, strict=True)):
        steps = (i-q[k-1]) % len(left) or len(left)
        ids = [(i-j) % len(left) for j in range(steps)]
        g = steps-1+sum(left[t].gap for t in ids)
        z = distance-m
        h = steps-1+sum(back[t-1].gap for t in ids)
        assert g-h == (m-left[i].hits)-(raw[k-1][0]-left[q[k-1]].hits)
        offsets[i] = g-z
        assert offsets[i] >= 0 and offsets[i]+left[i].hits == m
    return offsets


def restore(mask, c, stats):
    left, back = incoming(mask)
    out = flux["locate"](c)
    flags = [x.multiple for x in left]
    assert flags == flags[::-1]
    if not any(flags):
        q = [i for i in range(len(back)) if back[i-1].anchor]
        assert q == [i for i, r in enumerate(left) if r.anchor]
        return anchors(left, back, q, [(m, dist) for (m, dist, _), _ in out])
    right, right_flags = zip(*out)
    initial = next(row[0] for row, flag in reversed(out) if flag)
    result = [None]*len(left)
    for ids, a, b, group in zip(
        partition(list(range(len(left))), flags), partition(left, flags),
        partition(back, flags), partition(list(right), right_flags), strict=True,
    ):
        m, times, positions = first_two_layers(a, b, group, initial, stats)
        initial = m[-1]
        d = third_layer(a, b, m, times, positions)
        for i, value in zip(ids[:-1], d, strict=True):
            result[i] = value
    return result


def plain_c(mask, u, c):
    # This alternative uses u on multiple discharges and no labels on C.
    left, back = incoming(mask)
    q = [i for i, r in enumerate(left) if r.anchor]
    t = [u[i] if r.multiple else r.anchor for i, r in enumerate(left)][::-1]
    assert q == [i for i, r in enumerate(back) if r.multiple or t[i-1]]
    groups = []
    for g, e in runs(bytes(0 < x < 4 for x in c)):
        if groups and groups[-1][1]+1 == g:
            groups[-1][1] = e
        else:
            groups.append([g, e])
    assert len(groups) == len(q)
    raw = []
    for k, i in enumerate(q):
        start, end = groups[k]
        phase = u[i] if left[i].multiple else 1
        distance = (end-groups[k-1][1]) % len(mask) or len(mask)
        raw.append((end-start+2-phase, distance))
    return anchors(left, back, q, raw)


def bare_summaries(mask, offsets, bits, labels, actual):
    # Counts use only the order of the first-hit labels, including 4s.
    n = len(labels)
    ids = [i for i, x in enumerate(labels) if not x.wait]
    counts = [(i-ids[k-1]-1) % n for k, i in enumerate(ids)]
    rev = [i for i, x in enumerate(reversed(labels)) if not x.wait]
    after = [(i-rev[k-1]-1) % n for k, i in enumerate(rev)][::-1]
    assert counts == after[-1:]+after[:-1]
    left, back = incoming(mask)
    u = [bit if r.multiple else r.anchor for bit, r in zip(bits, left, strict=True)]
    for k, i in enumerate(ids):
        gap = (actual[i][0]-actual[ids[k-1]][1]) % len(mask)
        assert left[k].gap-offsets[k] == gap
        assert back[k-1].gap-offsets[k-1] == gap
        assert offsets[k] == offsets[-1-k]
        assert u[(k+1) % len(ids)] == u[-1-k]


def check(n):
    rows = flux["layers"]["reference"]["lap"](n)
    cols = [bytes(v) for v in zip(*rows, strict=True)]+[bytes(len(rows))]
    stats = Counter()
    c = bytes(len(rows))
    for j in range(n-1, 0, -1):
        l, s, u = cols[j-1:j+2]
        a = flux["mark"](l, s, u)
        short = reduced(a)
        actual = list(runs(bytes(map(bool, s))))
        starts = [int(bool(u[g])) for g, e in actual]
        labels = flux["read"](a)
        stats["twos"] += a.count(2)
        stats["unit"] += short.count(2)
        stats["long_gap"] += sum(
            r.selected and not r.multiple and r.b == 1 and r.gap > 5 for r in labels)
        propagate(labels, starts, stats)
        for x in labels:
            if x.gap <= 5:
                assert (x.selected or x.wait > 0) == (x.gap % 2 == 0)
        for erase in (False, True):
            bare = bytearray(short)
            expected, bits = [], []
            for (g, end), x, bit in zip(actual, labels, starts, strict=True):
                if erase and x.wait:
                    bare[g] = bare[end-1] = 0
                else:
                    expected.append(l.count(0, g, end) if x.selected else 0)
                    bits.append(bit if x.multiple else None)
            assert restore(bare, c, stats if not erase else Counter()) == expected
            offsets = plain_c(bare, bits, c)
            assert offsets == expected
            if erase:
                bare_summaries(bare, offsets, bits, labels, actual)
        c = a
    return [n, *(stats[f] for f in FIELDS)]


FIELDS = ["twos", "unit", "long_gap", "kept", "trials", "marked",
          "records", "positive", "missing"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n", *FIELDS)
    for n in args.widths or range(1, 37):
        print(*check(n))
