"""Evaluate the three layers from separate collision readings on even packed laps."""

import argparse
from collections import Counter
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path

reference = run_path(str(Path(__file__).with_name("rank-visible-check.py")))
runs = reference["runs"]


def partition(items, flags):
    """Cyclic records including a copy of the preceding delimiter."""
    starts = [i for i, flag in enumerate(flags) if flag]
    for k, last in enumerate(starts):
        first = starts[k-1]
        yield items[first:last+1] if first < last else items[first:]+items[:last+1]


def forward(block, selected):
    # The input is (R, b) on A, beginning at the preceding flag.
    first, *current = block
    lengths = [x[1] for x in block]
    kept = [i for i, (_, b) in enumerate(current, 1) if b > 1 or selected[i]]
    guaranteed = [i for i in kept if i > 1 or selected[i]]
    elapsed = list(accumulate((r+b for r, b in current), initial=0))
    times = [elapsed[v]-elapsed[u] for u, v in pairwise([0]+kept)]
    layer1 = sum(r for r, _ in current)+lengths[-1]-first[1]
    prefix = list(accumulate((r for r, _ in current), initial=0))
    layer2 = [
        lengths[i]-lengths[-1]-prefix[-1]+prefix[i] if i != 1 or selected[1] else lengths[i]
        for i in reversed(kept)
    ]
    layer3 = [r+b-lengths[i] for i, (r, b) in enumerate(current)]
    return (len(current), guaranteed, times), layer1, layer2, layer3


def reflected(block, selected):
    # The input is (J, h) on the reversed A reading.
    before = block[:-1]
    guaranteed = [i for i in range(1, len(block)) if (
        i == len(before) or selected[i] or (i > 1 and (selected[i-1] or block[i-1][1] > 1))
    )]
    prefix = list(accumulate((j for j, _ in before), initial=0))
    layer2 = [prefix[-1]-prefix[i] for i in reversed(guaranteed)]
    return (len(before), guaranteed), -prefix[-1], layer2, [-j for j, _ in before]


def right(block):
    # C detects only nonsingletons. Its record contains (m, distance, u).
    m = block[-1][0]
    return [t for _, t, _ in block[1:]], block[0][0]-m, [
        m-x for x, _, _ in reversed(block[1:])
    ]


def decode(a, b, c, initial, stats, selection=None):
    if selection is None:
        selection = ([v % 2 == 0 for _, v in a], [v % 2 == 0 for _, v in b])
    (count, guaranteed, times), x, xx, xxx = forward(a, selection[0])
    key, y, yy, yyy = reflected(b, selection[1])
    distances, z, zz = right(c)
    assert x+y+z == 0 and key == (count, guaranteed) and distances == times
    end = initial-z
    r = len(distances)
    extra = r-len(guaranteed)
    assert extra in (0, 1)
    stats["records"] += 1
    stats["optional"] += extra
    stats["absent"] += int(not extra and 1 not in guaranteed)
    stats["consecutive"] += count == 1
    positions = ([1] if extra else []) + guaranteed
    assert len(xx) == r
    yy += [0]*extra
    assert [i+j+k for i, j, k in zip(xx, yy, zz, strict=True)] == (
        [0]*len(guaranteed)+[end]*extra
    )
    m = [initial]+[1]*count
    for i, delta in zip(reversed(positions), zz, strict=True):
        m[i] = end-delta
    assert [i+j for i, j in zip(xxx, yyy, strict=True)] == [v-u for u, v in pairwise(m)]
    gaps = [0]*(count+1)
    for (i, j), distance in zip(pairwise([0]+positions), times, strict=True):
        total = distance-sum(m[i+1:j+1])
        for t in range(i+2, j+1):
            gaps[t] = -yyy[t-1]
        gaps[i+1] = total-sum(gaps[i+2:j+1])
    offsets = [-j-v for j, v in zip(yyy, gaps[1:], strict=True)]
    assert all(v > 0 for v in gaps[1:]) and all(v >= 0 for v in offsets)
    eligible = count > 1 and offsets[-1] == 0
    assert (eligible and b[-2][1] > 1) == (eligible and bool(c[-1][-1]))
    return end, list(zip(gaps[1:], offsets, m[:-1], strict=True)), eligible and bool(c[-1][-1])


def delimiters(episodes, c, mode):
    flags = [c.count(0, g, e) >= 2 for g, e in episodes]
    if mode == "all":
        return flags
    close = [
        flags[i-1] and flags[i] and (g-episodes[i-1][1]) % len(c) <= 3
        for i, (g, _) in enumerate(episodes)
    ]
    return [
        active and not (close[i] and close[(i+1) % len(flags)])
        for i, active in enumerate(flags)
    ]


def check_site(columns, j, stats, mode):
    x, u = columns[j:j+2]
    p = len(x)
    episodes = list(runs(bytes(bool(v) for v in x)))
    a = bytes(bool(v and l) for v, l in zip(x, columns[j-1], strict=True))
    c = bytes(bool(v and w) for v, w in zip(x, u, strict=True))
    flags = delimiters(episodes, c, mode)
    assert flags == flags[::-1]
    stats["episodes"] += len(flags)
    hits = list(runs(a))
    assert len(flags) == len(hits)
    expected = reference["incoming"](j, columns)
    marks = bytearray(a)
    for i, (start, end) in enumerate(hits):
        if not flags[i] and not (end-start) % 2 and (hits[i-1][1]-hits[i-1][0]) % 2:
            marks[start] = 2
    if not any(flags):
        assert marks == expected
        return

    incoming = [((s-hits[i-1][1]) % p, e-s) for i, (s, e) in enumerate(hits)]
    parity = 1-j % 2
    q = [(2*g+parity-1, 2*e+parity) for g, e in runs(c[parity::2])]
    outgoing = [(e-g, (e-q[i-1][1]) % p or p, c[g]) for i, (g, e) in enumerate(q)]
    c_flags = delimiters(q, c, mode)
    assert c_flags == [flag for flag, (g, e) in zip(flags, episodes, strict=True) if e-g > 1]
    indices = list(partition(list(range(len(flags))), flags))
    initial = next(row[0] for row, flag in zip(reversed(outgoing), reversed(c_flags)) if flag)
    for ids, left, rev, right_block in zip(
        indices, partition(incoming, flags), partition(incoming[::-1], flags[::-1]),
        partition(outgoing, c_flags), strict=True
    ):
        initial, fields, mark = decode(left, rev, right_block, initial, stats)
        if mark:
            marks[hits[ids[-1]][0]] = 2
        for (i, k), (gap, offset, m) in zip(pairwise(ids), fields, strict=True):
            g, e = episodes[i]
            assert gap == (episodes[k][0]-e) % p and offset == hits[i][0]-g and m == e-g
    assert marks == expected


def check(n, mode="all"):
    rows = reference["lap"](n)
    columns = list(zip(*rows, strict=True))+[(0,)*len(rows)]
    stats = Counter()
    for j in range(1, n):
        check_site(columns, j, stats, mode)
    return [n, len(rows), *(stats[k] for k in FIELDS)]


FIELDS = ["episodes", "records", "optional", "absent", "consecutive"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    parser.add_argument("--ends", action="store_true", help="omit internal short-gap flags")
    args = parser.parse_args()
    print("n period", *FIELDS)
    for n in args.widths or range(2, 37, 2):
        if n < 2 or n % 2:
            parser.error("expected a positive even width")
        print(*check(n, "ends" if args.ends else "all"))
