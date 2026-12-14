"""Reconstruct the collision lists from first hits labelled only by u, Q and W."""

import argparse
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

sole = run_path(str(Path(__file__).with_name("rank-flux-sole.py")))
flux = sole["flux"]
runs = flux["runs"]


class Reading(NamedTuple):
    gap: int
    b: int
    u: int
    q: bool
    w: bool


class Group(NamedTuple):
    excess: int
    wait: int
    height: int
    weight: int


def receive(left, site, right):
    """Only this step uses the piles to create the input and comparison target."""
    occupied = list(runs(bytes(map(bool, site))))
    hits = list(runs(bytes(bool(l and s) for l, s in zip(left, site, strict=True))))
    raw = []
    actual = []
    for i, ((g, end), (start, stop)) in enumerate(zip(occupied, hits, strict=True)):
        assert end == stop
        u = int(right[g] > 0)
        visible = site[g] > 1 or u
        q = bool(visible and end-g > 1)
        w = bool(visible and start-g+site[g] > 1)
        raw.append(Reading((start-hits[i-1][1]) % len(site), end-start, u, q, w))
        actual.append((start-g, end-start))
    c = bytes(bool(s and r) for s, r in zip(site, right, strict=True))
    return raw, c, actual


def summary(raw, c):
    """The visible-only summaries and a on visible entries, zero elsewhere."""
    n = len(raw)
    ids = [i for i, x in enumerate(raw) if x.q or x.w]
    assert [x.w for x in raw] == [x.q for x in reversed(raw)]
    mask = bytearray(len(c))
    time = 0
    for i, x in enumerate(raw):
        time += x.gap
        if x.q or x.w:
            mask[time:time+x.b] = bytes([1])*x.b
            # The anchor routine needs Q and u. No true discharge count is supplied.
            known_multi = (x.q and not x.u) or (x.w and not raw[(i+1) % n].u)
            mask[time] = 3 if known_multi else 2 if x.u and x.b == 1 else 1
        else:
            assert x.b == 1
        time += x.b
    assert time == len(mask)
    if not ids:
        assert not any(c)
        return [0]*n, []
    # The input starts with the cyclic zero gap, while C starts at the root.
    # Only the ordered Q lengths and distances enter the anchor decoder.
    offsets = sole["plain_c"](mask, [raw[i].u for i in ids], c)
    kept = flux["read"](mask)
    visible_a = [0]*n
    for k, i in enumerate(ids):
        visible_a[i] = offsets[k]
        assert offsets[k] == offsets[-1-k]
    q = [k for k, i in enumerate(ids) if raw[i].q]
    result = []
    for t, k in enumerate(q):
        x = raw[ids[k]]
        count = (k-q[t-1]) % len(ids) or len(ids)
        elapsed = sum(kept[k-d].gap+kept[k-d].b for d in range(count))
        z = kept[k].gap-offsets[k]
        m = offsets[k]+x.b
        excess = elapsed-m+1-x.u
        # These last two amounts come from separate sender readings.
        h = kept[-1-k].b
        result.append(Group(excess, z*x.u, h, elapsed-excess))
    return visible_a, result


def distance(positions, n):
    return [b-a for a, b in pairwise(positions+[positions[0]+n])]


def restore(raw, visible_a, sender, stats):
    n = len(raw)
    rev = raw[::-1]
    forward, backward, delta = [], [], []
    x, y, heights = [], [], []
    middle = []
    for i, (f, r) in enumerate(zip(raw, rev, strict=True)):
        j = (i+1) % n
        forward.extend([i]*(f.gap-1))
        backward.extend([i]*(r.gap-1))
        if f.gap > 1:
            val = f.b-1 if visible_a[i] and raw[j].gap == 1 else 0
            x.extend([0]*(f.gap-2)+[val])
        if r.gap > 1:
            val = rev[j].b-1 if not visible_a[j] else 0
            y.extend([0]*(r.gap-2)+[val])
        # Every nonzero interior contribution must agree on both readings.
        b = f.b-1 if not visible_a[i] and raw[j].gap == 1 else 0
        h = rev[j].b-1 if not visible_a[j] and r.gap == 1 else 0
        assert b == h
        middle.append(b)
    for c, wait, height, _ in sender:
        assert 0 <= wait <= c and c > 0
        delta.extend([1]*(c-wait)+[0]*wait)
        heights.extend([0]*(c-1)+[height])
    assert len(forward) == len(backward) == len(delta) > 0
    # Cut the reversed list at the same token, inside its cyclic last run.
    offset = sender[0].excess-sender[0].wait if forward[0] == 0 else 0
    if offset:
        assert backward[-offset:] == [n-1]*offset
        backward = [-1]*offset+backward[:-offset]
        y = y[-offset:]+y[:-offset]
    assert all(p-q == d for p, q, d in zip(forward, backward, delta, strict=True))
    df, dr = distance(forward, n), distance(backward, n)
    recovered = [delta[0]]
    for a, b in zip(df, dr, strict=True):
        recovered.append(recovered[-1]+a-b)
    assert recovered == delta+[delta[0]]
    for t, width in enumerate(df):
        assert bool(heights[t]) == bool(width)
        multiple = bool(width and (width > 1 or recovered[t]))
        term = (heights[t]-1)*multiple-recovered[t]*bool(width)
        assert x[t]+term == y[t]

    # From token distances recover one record per group.
    result = []
    first = start = 0
    for t, width in enumerate(df):
        if not width:
            continue
        a = recovered[first:t+1].count(0)
        phase = int(a > 0)
        first_b = x[t]
        inside = [middle[(start+i) % n] for i in range(width-1)]
        if phase and inside:
            assert inside[0] == 0
            inside[0] = first_b
        weight = sender[len(result)].weight
        last = weight-2*width-sum(inside)
        assert last >= 0
        result.append([(a if i == 0 else 0, v+1) for i, v in enumerate(inside+[last])])
        first = t+1
        start += width
    assert len(result) == len(sender) and start == n
    flat = [row for group in result for row in group]
    stats["tokens"] += len(delta)
    stats["shifted"] += sum(delta)
    stats["initial"] += sum(v > 0 for v in x)
    stats["interior"] += sum(v > 0 for v in middle)
    stats["groups"] += len(result)
    stats["width"] = max(stats["width"], max(map(len, result)))
    stats["excess"] = max(stats["excess"], max(g.excess for g in sender))
    stats["silent"] += sum(a > 0 and not v for (a, _), v in zip(flat, visible_a, strict=True))
    return flat


def check(n):
    rows = flux["layers"]["reference"]["lap"](n)
    columns = [bytes(v) for v in zip(*rows, strict=True)]+[bytes(len(rows))]
    stats = Counter()
    sender = None
    for j in range(1, n):
        raw, c, actual = receive(*columns[j-1:j+2])
        visible_a, groups = summary(raw, c)
        if j == 1:
            assert all(not a for a, _ in actual)
        else:
            assert raw[0].gap > 1
            assert restore(raw, visible_a, sender, stats) == actual
        sender = groups
    assert not sender
    return [n, *(stats[f] for f in FIELDS)]


FIELDS = ["groups", "tokens", "shifted", "initial", "interior", "silent", "width", "excess"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n", *FIELDS)
    for n in args.widths or range(2, 37):
        print(*check(n), flush=True)
