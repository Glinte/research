"""Restore silent wait lengths from labels on the first hit of each run."""

import argparse
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

flux = run_path(str(Path(__file__).with_name("rank-flux-check.py")))
runs = flux["runs"]


def move_to_hit(mask):
    moved = bytearray(mask)
    for i, x in enumerate(mask):
        if x == 4:
            moved[i] = 0
            moved[mask.index(1, i)] = 4
    return moved


class Run(NamedTuple):
    r: int
    b: int
    tag: int


def read(mask):
    hits = list(runs(bytes(map(bool, mask))))
    return [Run((g-hits[i-1][1]) % len(mask), e-g, mask[g])
            for i, (g, e) in enumerate(hits)]


class Coarse(NamedTuple):
    z: int
    m: int
    b: int
    q: bool
    w: bool
    multi: bool


def coarse(sender, receiver):
    # Delete whole waits from the sender mask, keeping the tick count.
    bare = bytes(0 if x == 4 else x for x in sender)
    c = bytes(2 if x == 4 else x for x in receiver)
    states = flux["decode"](bare, c, Counter())
    return [Coarse(z, a+b, b, a+b > 1, a > 0 or w, x.multiple)
            for x, (z, a, b, _, w) in zip(flux["read"](bare), states, strict=True)]


class Sender(NamedTuple):
    gap: int
    correction: int
    multi: bool
    amount: int


def scheduled(data, reverse=False):
    """Supply common fields and either Q lengths or birth piles, never both."""
    if reverse:
        data = data[::-1]
        data = [Coarse(data[i-1].z, x.m, x.b, x.w, x.q, x.multi)
                for i, x in enumerate(data)]
    positions = [i for i, x in enumerate(data) if x.q]
    groups = []
    skipped = []
    for k, i in enumerate(positions):
        at = data[i]
        n = len(data)
        steps = (i-positions[k-1]) % n or n
        gap = sum(data[i-t].z for t in range(steps))+steps-1
        correction = gap-at.z if steps > 1 and data[i-1].w else 0
        # A previous Q with a sole discharge certifies the current u.
        skipped.append(not data[positions[k-1]].multi and not data[i-1].w)
        amount = at.b if reverse else at.m
        groups.append(Sender(gap, correction, at.multi, amount))
    return [(x, groups[(k+1) % len(groups)] if skipped[(k+1) % len(groups)] else None)
            for k, x in enumerate(groups) if not skipped[k]]


def boundaries(word, reverse):
    # The reflected list has J at index i and h in place of b.
    return [i for i, x in enumerate(word)
            if x.tag > 1 or (word[i-1].tag == 1 and (word[i-1] if reverse else x).r > 1)]


def blocks(word, reverse=False):
    starts = boundaries(word, reverse)
    for i, j in pairwise(starts+[starts[0]+len(word)]):
        yield [word[t % len(word)] for t in range(i, j)]


def check_site(sender, receiver, actual, site, stats):
    a = read(receiver)
    back = a[::-1]
    starts = boundaries(a, False)
    assert starts == boundaries(back, True)
    direct = list(blocks(a))
    mirror = list(blocks(back, True))
    left = coarse(sender, receiver)
    # The coarsened list is the actual list with the silent waits removed.
    for x, y in zip(left, reversed(left), strict=True):
        assert x.q == y.w and x.multi == y.multi
    schedule = scheduled(left)
    reflected = scheduled(left, True)
    assert all(x.tag == 1 for x in a[:starts[0]])
    assert len(direct) == len(mirror) == len(schedule) == len(reflected)
    out = bytearray(receiver)
    hits = list(runs(bytes(map(bool, receiver))))
    births = [g for g, _ in runs(bytes(map(bool, site)))]
    assert len(births) == len(hits)
    for k, (fwd, rev, (s, extra), (sr, extra_r)) in enumerate(
            zip(direct, mirror, schedule, reflected, strict=True)):
        nxt = direct[(k+1) % len(direct)][0]
        u = int(fwd[0].tag > 1)
        assert [x.tag for x in rev] == [x.tag for x in fwd]
        assert s[:3] == sr[:3] and bool(extra) == bool(extra_r)
        if extra:
            assert extra[:3] == extra_r[:3]
        assert fwd[0].r == s.gap+2-u
        assert s.multi == (not u or (not extra and len(fwd) > 1))
        assert [x.r for x in fwd[1:]] == (
            ([extra.gap+2] if extra else [])+[1]*(len(fwd)-1-int(bool(extra))))
        assert [x.b for x in fwd[1:-1]] == [x.b for x in rev[2:]]
        current = u*(fwd[0].r-1)
        following = (nxt.tag > 1)*(nxt.r-1)
        front = sum(x.r for x in fwd[1:])+nxt.r-following+current
        other = sum(x.r for x in rev)
        following_group = schedule[(k+1) % len(schedule)][0]
        delta = following_group.correction-s.correction
        assert front-other+delta == 0
        tail = 1 if nxt.tag > 1 else following_group.gap+2
        internal = len(fwd)-1+(extra.gap+1 if extra else 0)
        recovered = front-internal-tail
        assert recovered == current
        # Project the two readings of the sender separately.
        first = fwd[0].b if u and s.multi else 0
        h = rev[u].b if len(rev) > u else 0
        assert h == first + (sr.amount-1 if sr.multi else 0) + (
            extra_r.amount-1 if extra else 0)
        lengths = [x.b for x in fwd[1:-1]]
        if extra:
            ends = [s.amount-1, *lengths, extra.amount-len(fwd)-sum(lengths)]
        elif len(fwd) == 1:
            ends = [s.amount-2+u]
        else:
            head = first if u else rev[1].b
            ends = [head, *lengths, s.amount-len(fwd)-1+u-sum(lengths)-head]
        assert ends == [x.b for x in fwd]
        absence = recovered-s.correction
        assert (absence > 0) == bool(u)
        t = hits[starts[k]][0]
        assert t-absence == births[starts[k]]
        stats["groups"] += 1
        stats["merged"] += int(bool(extra))
        stats["shortened"] += int(bool(s.correction))
        if fwd[0].tag == 4:
            out[t], out[t-absence] = 1, 4
            stats["waits"] += 1
            stats["adjusted"] += int(bool(s.correction))
    assert out == actual


def check(n):
    rows = flux["layers"]["reference"]["lap"](n)
    columns = [bytes(v) for v in zip(*rows, strict=True)]+[bytes(len(rows))]
    stats = Counter()
    sender = None
    for j in range(1, n):
        original = flux["mark"](*columns[j-1:j+2])
        receiver = move_to_hit(original)
        if sender is not None:
            check_site(sender, receiver, original, columns[j], stats)
        sender = receiver
    return [n, len(rows), *(stats[k] for k in FIELDS)]


FIELDS = ["groups", "merged", "shortened", "waits", "adjusted"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n period", *FIELDS)
    for n in args.widths or range(2, 37):
        print(*check(n))
