"""Verify the ten open sites separating silent waits from single-hit marks."""

from itertools import product
from pathlib import Path
from runpy import run_path

gap = run_path(str(Path(__file__).with_name("rank-gap-strip.py")))
counts = run_path(str(Path(__file__).with_name("rank-hit-counts.py")))["counts"]
base = gap["base"]
Column, episodes = base["Column"], base["episodes"]
LENGTH, LEGAL = gap["LENGTH"], gap["LEGAL"]
SITES = range(-6, 4)
CUTS = range(-6, 5)


def center(x, y):
    """Replace the 105-tick middle gap by two equal gaps and one wait."""
    assert (x, y) in LEGAL
    c = gap["center"](0, y)
    a = 12+4*x
    e = 46-2*x
    start = 92+e
    end = start+a
    assert end+1+e == 197
    c.left[start-1] = c.left[end] = c.left[end+1] = 1
    for t in range(start, end+1):
        c.surplus[t] = 1
        c.pile[t] = 1+y*(t-start)
    c.right[end] = 0
    return c


def successor(c):
    """The paired 46-tick waits occur only at site one of a y piece."""
    left = c.support()
    right, pile = [-1]*LENGTH, [0]*LENGTH
    for start, end in episodes(c.right):
        hit = next(t for t in range(start, end) if left[t % LENGTH])
        a = hit-start
        assert a in (0, 1, 35, 46, 107)
        if a == 46:
            v = ([0, 1, 0, 1, 1, 1]*8)[:46]
            assert start in (92, 151)
            if start == 151:
                v.reverse()
        else:
            v = ([0, 1, 1, 1, 0, 1]*18)[:a]
        value = c.pile[start-1]-1
        for t in range(start, end):
            i = t % LENGTH
            pile[i] = value
            right[i] = v[t-start] if t < hit else int(t < end-1)
            value = 1-left[i]+value*right[i]
        assert value == 0
    start = c.right.index(1)
    for t in range(start-1, start-LENGTH, -1):
        if right[t] < 0:
            right[t] = right[t+1]
    return Column(c.outgoing(), pile, left, right)


def strip(x, y):
    data = {0: center(x, y)}
    for r in range(-1, -7, -1):
        data[r] = base["predecessor"](data[r+1])
    for r in range(1, 4):
        data[r] = successor(data[r-1])
    return data


def check_column(c, previous):
    assert min(c.surplus) == min(c.outgoing()) == 0
    assert max(c.surplus) <= 13 and max(c.outgoing()) <= 13
    if previous:
        assert previous.support() == c.left and c.support() == previous.right
        assert previous.outgoing() == c.surplus
    for t, value in enumerate(c.pile):
        left, right = c.left[t], c.right[t]
        z = (t+1) % len(c.pile)
        nxt = c.pile[z]
        assert left in (0, 1) and right in (0, 1) and value >= 0
        if value:
            assert nxt == 1-left+value*right
            assert not left or c.left[z]
        else:
            assert not nxt or left
            assert c.right[z] == right
            if previous:
                assert nxt == max(0, previous.pile[t]-1)
        if not right:
            assert c.right[z] == int(value > 1)
        assert c.surplus[z]-c.surplus[t] == (left if value else -nxt)


def edge(data, r):
    if r == 4:
        c = data[3]
        return c.outgoing(), list(zip(c.support(), c.right, strict=True))
    return base["edges"](data, r)


def reflection(data, other):
    for r in CUTS:
        d, pair = edge(data, r)
        dd, pairs = edge(other, r)
        assert d[0] == dd[0]
        mirrored, target = d+dd, pair+pairs
        right = data[r].right+other[r].right if r < 4 else []
        for t in range(LENGTH):
            offset = LENGTH+30-t+r
            for z in range(1, 14):
                assert (d[t] >= z) == (mirrored[offset+z] >= z)
            index = offset+d[t]
            count = 1+d[t]-d[(t+1) % LENGTH]
            assert (count == 0) == (pair[t] == (1, 1))
            if count:
                assert target[index] == pair[t]
                assert all(target[index-i] == (1, 1) for i in range(1, count))
                if r < 4:
                    if pair[t] == (0, 1):
                        assert right[index] == right[t]
                    for i in range(1, count):
                        assert right[index-i] == int(i > 1)


def incoming(c):
    return bytes(s*l for s, l in zip(c.support(), c.left, strict=True))


def projections(pieces):
    codes = {}
    for (x, y), data in pieces.items():
        c = data[0]
        s = c.support()
        a, b = incoming(c), incoming(data[1])
        assert counts(a, b) == ([90, 59+2*x-y, 103-2*x], [2, y, 2])
        code = bytearray(a)
        for t, end in episodes(s):
            visible = c.pile[t] > 1 or c.right[t]
            q = visible and end-t > 1
            hit = next(i for i in range(t, end) if a[i])
            assert t < hit
            if end-hit == 1:
                assert q == y and hit == 150+2*x
                code[hit] += q
        codes[x, y] = bytes(code)
        # An extension to a packed lap would force a two-tick empty run.
        first = data[-6]
        assert first.pile[27:32] == [8, 1, 1, 0, 2]
        assert first.left[27:32] == [0, 1, 1, 1, 0] and first.surplus[28] == 0
    assert len(set(codes.values())) == 3
    return codes


def check_pieces():
    pieces = {key: strip(*key) for key in LEGAL}
    discharges = base["discharges"]
    for r, k in zip(SITES, (2, 2, 2, 2, 2, 2, 0, 0, 11, 12), strict=True):
        prefix = discharges(pieces[0, 0][r])[:k]
        for data in pieces.values():
            records = discharges(data[r])
            assert records[:k] == prefix
            reflected = [(b, a, g, q, p) for a, b, g, p, q in reversed(records)]
            assert reflected == records[k:]+prefix
    for key, other in product(LEGAL, repeat=2):
        a, b = pieces[key], pieces[other]
        reflection(a, b)
        previous = None
        for r in SITES:
            c = a[r].join(b[r])
            check_column(c, previous)
            previous = c
            assert discharges(c) == discharges(a[r])+discharges(b[r])
            side = int(r > 0)
            if key[side] == other[side]:
                assert incoming(a[r]) == incoming(b[r])
                assert a[r].support() == b[r].support()
                if r not in (0, 1):
                    assert a[r] == b[r]
                if r == 1:
                    assert a[r].pile == b[r].pile and a[r].right == b[r].right
        for r in CUTS:
            if key[int(r > 0)] == other[int(r > 0)]:
                assert edge(a, r)[0] == edge(b, r)[0]
    return projections(pieces)


def factors(codes, k):
    p, q = 2**k+1, 2**k+3
    labels = [(i % (2*p) == 0, i % (2*q) == q) for i in range(-p*q, p*q+1)]
    assert labels == labels[::-1]
    ticks = b"".join(codes[key] for key in labels)
    width = 2*q
    size = len(labels)-width+1
    # Compare exact factors by their sequence of distinct fixed-size codes.
    names = {code: i for i, code in enumerate(codes.values())}
    text = bytes(names[ticks[i:i+LENGTH]] for i in range(0, len(ticks), LENGTH))
    assert len({text[i:i+width] for i in range(size)}) == size
    print(k, size)


if __name__ == "__main__":
    codes = check_pieces()
    for k in range(1, 8):
        factors(codes, k)
