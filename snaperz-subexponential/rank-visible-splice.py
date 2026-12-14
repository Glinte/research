"""Check physical exchanges of visible records directly on even packed laps."""

import argparse
from collections import Counter, defaultdict
from itertools import pairwise, product
from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from snaperz import sweep


class Episode(NamedTuple):
    birth: int
    drop: int
    a: int
    b: int
    h: int
    discharges: int


class Key(NamedTuple):
    mass: int
    gap: int
    length: int
    reflected: int


class Flags(NamedTuple):
    a: int
    multiple: bool
    hidden: bool
    transfer: bool


class Record(NamedTuple):
    start: int
    mirror: int
    flags: Flags


def lap(n):
    """Use ordinary sweeps to obtain all inverse rows, including the return."""
    pack = bytes if n < 256 else tuple
    root = pack((n,)+(0,)*(n-1))
    rows = [root]
    while (x := pack(sweep(rows[-1]))) != root:
        rows.append(x)
    return [root, *rows[:0:-1], root]


def visible(rows, j):
    result = []
    for t, (x, y) in enumerate(pairwise(rows)):
        if not x[j]:
            continue
        if not rows[t-1][j]:
            g, a, discharges = t, 0, 0
        a += int(not x[j-1])
        discharges += int(j+1 == len(x) or not x[j+1])
        if not y[j]:
            b, h = t+1-g-a, rows[g][j]
            assert b >= 1 and discharges >= 1
            if h > 1 or b > 1:
                result.append(Episode(g, t, a, b, h, discharges))
            else:
                assert g == t
    for x, y in zip(result, reversed(result)):
        assert (x.a, x.b, x.h, x.discharges) == (y.a, y.h, y.b, y.discharges)
    return result


def gap(rows, j, previous, following):
    start = previous.drop+1
    hidden = any(rows[t][j] for t in range(start, following.birth))
    transfer = rows[previous.drop][j] > 1
    assert not (hidden and transfer)
    for t in range(start, following.birth+1):
        assert transfer == (j+1 < len(rows[t]) and rows[t][j+1] > 0)
    return following.birth-start, hidden, transfer


def records(rows, j):
    events = visible(rows, j)
    n, period = len(rows[0]), len(rows)-1
    for k, (prev, cur) in enumerate(pairwise(events)):
        rev, following = events[-2-k], events[-1-k]
        z, hidden, transfer = gap(rows, j, prev, cur)
        assert (z, hidden, transfer) == gap(rows, j, rev, following)
        start, end = prev.drop+1, cur.drop+1
        first, last = rev.birth-1, following.birth-1
        mass = sum(rows[start][:j])
        final = sum(rows[end][:j])
        key = Key(mass, z, cur.a+cur.b, cur.a+cur.h)
        assert final-mass == key.length-key.reflected
        assert end-start == z+key.length and last-first == z+key.reflected
        assert (mass-n-start) % period == last
        assert (final-n-end) % period == first
        assert mass == sum(rows[last][:j]) and final == sum(rows[first][:j])
        flags = Flags(cur.a, cur.discharges > 1, hidden, transfer)
        yield key, Record(start, first, flags)


def fill(left, right, j):
    """Fill the center even on a proposal that produces a negative pile."""
    p = sum(left[:j])
    return tuple(left[:j]) + (sum(right[:j+1])-p,) + tuple(right[j+1:])


def legal(rows, j, x, y, steps):
    """Test a closed interval with both update directions and the support."""
    previous = None
    for t in range(steps+1):
        row = fill(rows[x+t], rows[y+t], j)
        if row[j] < 0 or bool(row[j]) != bool(rows[x+t][j]):
            return False
        # All prefix inequalities come from one of the source rows.
        if previous is not None and (inverse_sweep(previous) != row or sweep(row) != previous):
            return False
        previous = row
    return True


def check(rows, j, key, left, right):
    p, z, m, reflected = key
    l, u, x = left
    r, v, y = right
    gap_ok = not (x.hidden and y.transfer)
    episode_ok = not y.multiple or x.a == y.a
    # Split at the empty tick just before the visible birth. The
    # reflected interval instead begins with the visible episode.
    assert legal(rows, j, l, r, z-1) == gap_ok
    assert legal(rows, j, l+z-1, r+z-1, m+1) == episode_ok
    assert legal(rows, j, u, v, reflected+1) == episode_ok
    assert legal(rows, j, u+reflected+1, v+reflected+1, z-1) == gap_ok
    for t, other, rank in ((0, z+reflected, p), (z+m, 0, p+m-reflected)):
        row = fill(rows[l+t], rows[r+t], j)
        assert row[j] == 0
        for _ in range(rank-1):
            row = sweep(row)
        assert retiming_word(row) == fill(rows[u+other], rows[v+other], j)
    return gap_ok, episode_ok


def inspect(widths, exhaustive, site):
    totals, examples = Counter(), {}
    count = 0
    for n in widths:
        rows = lap(n)
        for j in range(1, n) if site is None else [site]:
            groups = defaultdict(list)
            for key, record in records(rows, j):
                groups[key].append(record)
                count += 1
            for key, group in groups.items():
                if n > exhaustive:
                    # Keep the first occurrence of every flag tuple.
                    group = {r.flags: r for r in reversed(group)}.values()
                for left, right in product(group, repeat=2):
                    ok = check(rows, j, key, left, right)
                    totals[ok] += 1
                    if not all(ok) or left.flags.a != right.flags.a:
                        examples.setdefault(ok, (n, j, key, left, right))
    print("records", count, "ordered pairs", totals.total())
    for ok in product((True, False), repeat=2):
        print("gap_ok", ok[0], "episode_ok", ok[1], "pairs", totals[ok])
        if ok in examples:
            print("  example", *examples[ok])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", type=int, nargs="*", default=list(range(2, 39, 2)))
    parser.add_argument("--all-through", type=int, default=18,
                        help="check all pairs through this width, then all pairs of flag classes")
    parser.add_argument("--site", type=int, help="check one receiving site")
    args = parser.parse_args()
    if any(n < 2 or n % 2 for n in args.widths):
        parser.error("use positive even widths")
    if args.site is not None and not 1 <= args.site < min(args.widths):
        parser.error("site must be internal at every supplied width")
    inspect(args.widths, args.all_through, args.site)
