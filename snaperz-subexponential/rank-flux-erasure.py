"""Reconstruct collision runs using the two sparse marks of rank-flux-erasure.md."""

import argparse
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

tokens = run_path(str(Path(__file__).with_name("rank-flux-tokens.py")))
lap = tokens["flux"]["layers"]["reference"]["lap"]


class Reading(NamedTuple):
    r: int
    b: int
    p: bool
    q: bool
    w: bool


class Group(NamedTuple):
    z: int
    k: int
    value: int  # M on one reading and H on the other


def sparse(raw, actual, even, stats):
    """Start from A with long-gap P and the sparse u marks of (1)."""
    p, u = [], []
    for x, (a, _) in zip(raw, actual, strict=True):
        if even:
            marked = x.b % 2 == 0
        elif x.gap <= 5:
            marked = x.gap % 2 == 0
        else:
            marked = a > 0
            stats["p_slots"] += 1
            stats["p_ones"] += marked
        assert marked == (a > 0)
        p.append(marked)
        stats["runs"] += 1
    for i, x in enumerate(raw):
        if not p[i]:
            u.append(x.b > 1)
        elif not p[i-1] or raw[i-1].b == 1:
            u.append(bool(x.u))
            stats["u_slots"] += 1
            stats["u_ones"] += x.u
        else:
            u.append(None)
    result = []
    for i, x in enumerate(raw):
        if p[i] and x.b > 1:
            q = w = True
        else:
            w = u[(i+1) % len(raw)]
            q = w if p[i] else x.b > 1
        assert (q, w) == (x.q, x.w)
        result.append(Reading(x.gap, x.b, p[i], q, w))
    return result


def durations(c):
    """Read the outgoing mask, using P only at starts of groups."""
    result = []
    for x in c:
        if x.r > 1:
            result.append(1-x.p)
        result[-1] += x.b+1
    return iter(result)


def summaries(data, c):
    m = durations(c)
    positions = [i for i, x in enumerate(data) if x.q or x.w]
    size = len(data)
    forward, backward = [], []
    for j, i in enumerate(positions):
        x = data[i]
        n = (i-positions[j-1]) % size or size
        z = x.r+sum(data[i-t].r+1 for t in range(1, n))
        a = next(m)-x.b if x.q else 0
        assert (a > 0) == x.p
        forward.append((z-a, a, x.b, x.q, x.w, n-1))
    assert next(m, None) is None
    for i, x in enumerate(reversed(forward)):
        y = forward[-i % len(forward)]
        backward.append((y[0], x[1], x[2], x[4], x[3], y[5]))
    assert [x[:2]+x[3:] for x in forward] == [x[:2]+x[3:] for x in backward]
    return forward, backward


def schedule(records, reflected):
    """Find the merge flags without using a discharge bit or initial right support."""
    ids = [i for i, x in enumerate(records) if x[3]]
    groups, discard = [], []
    for j, i in enumerate(ids):
        steps = (i-ids[j-1]) % len(records) or len(records)
        total = sum(records[i-t][0] for t in range(steps))+steps-1
        z, a, b = records[i][:3]
        groups.append(Group(total, total-z, b if reflected else a+b))
        discard.append(steps == 1 and not records[ids[j-1]][4])
    result = []
    for i, g in enumerate(groups):
        k = (i+1) % len(groups)
        if discard[i]:
            assert not discard[k]
        else:
            result.append((g, groups[k] if discard[k] else None))
    return result


def check_site(data, fwd, rev, actual, stats):
    mirror = data[::-1]
    n = len(data)
    starts = [i for i, x in enumerate(data) if x.p or (not data[i-1].p and x.r > 1)]
    assert starts == [i for i, x in enumerate(mirror)
                      if x.p or (not mirror[i-1].p and mirror[i-1].r > 1)]
    assert len(starts) == len(fwd) == len(rev)
    found = [None]*n
    for t, (i, j) in enumerate(pairwise(starts+[starts[0]+n])):
        a = [data[k % n] for k in range(i, j)]
        r = [mirror[k % n] for k in range(i, j)]
        assert [(x.p, x.q, x.w) for x in a] == [(x.p, x.w, x.q) for x in r]
        left, extra = fwd[t]
        other, extra_r = rev[t]
        assert left[:2] == other[:2]
        assert bool(extra) == bool(extra_r) == (len(a) > 1 and a[1].r > 1)
        if extra:
            assert extra[:2] == extra_r[:2]
            assert extra.z+2 == a[1].r
            stats["merges"] += 1
        v, count = a[0].p, len(a)
        assert a[0].r == left.z+2-v
        assert all(x.r == 1 for x in a[1+bool(extra):])
        following = fwd[(t+1) % len(fwd)][0]
        front = sum(x.r for x in a[1:])+data[j % n].r-data[j % n].p*following.z+v*left.z
        assert front-sum(x.r for x in r)+following.k-left.k == 0
        multiple = not extra and count > v
        x = a[0].b if v and multiple else 0
        y = r[v].b if count > v else 0
        assert x == y-multiple*(other.value-1)-(extra_r.value-1 if extra else 0)
        interior = [x.b for x in a[1:-1]]
        assert interior == [x.b for x in r[2:]]
        if extra:
            lengths = [left.value-1, *interior, extra.value-count-sum(interior)]
        elif count == 1:
            lengths = [left.value-2+v]
        else:
            first = x if v else r[1].b
            lengths = [first, *interior, left.value-count-1+v-first-sum(interior)]
        wait = v*left.z-left.k
        for k, b in enumerate(lengths):
            found[(i+k) % n] = (0 if k else wait, b)
        stats["records"] += 1
        if not (a[0].q or a[0].w) and wait:
            stats["waits"] += 1
            stats["corrected"] += left.k > 0
    assert found == actual


def check(n):
    rows = lap(n)
    columns = [bytes(v) for v in zip(*rows, strict=True)]+[bytes(len(rows))]
    stats = Counter()
    previous = None
    for j in range(1, n+1):
        if j == n:
            data = []
        else:
            raw, _, actual = tokens["receive"](*columns[j-1:j+2])
            data = sparse(raw, actual, n % 2 == 0, stats)
        if previous is not None:
            direct, reflected = summaries(previous, data)
            if data:
                sender = schedule(direct, False), schedule(reflected, True)
                check_site(data, *sender, actual, stats)
        previous = data
    return [n, *(stats[f] for f in FIELDS)]


FIELDS = ["runs", "p_slots", "p_ones", "u_slots", "u_ones", "records", "merges", "waits", "corrected"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n", *FIELDS)
    for n in args.widths or range(2, 37):
        print(*check(n), flush=True)
