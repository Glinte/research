"""Decode visible predictions from separately marked incoming collision masks."""

import argparse
from itertools import pairwise

from snaperz import sweep


def lap(n):
    rows = [(n,)+(0,)*(n-1)]
    while (row := sweep(rows[-1])) != rows[0]:
        rows.append(row)
    return rows[:1]+rows[:0:-1]


def runs(bits):
    t = 0
    while (begin := bits.find(1, t)) >= 0:
        t = bits.find(0, begin)
        if t < 0:
            t = len(bits)
        yield begin, t


def incoming(j, columns):
    """Make only the marks required at the input of the decoder."""
    support = bytes(x > 0 for x in columns[j])
    marked = bytearray(x and y > 0 for x, y in zip(support, columns[j-1], strict=True))
    episodes = list(runs(support))
    for k, (g, end) in enumerate(episodes):
        hit = marked.index(1, g, end)
        prev = episodes[k-1][0]
        if g < hit and columns[j-1][prev] and columns[j+1][g]:
            marked[hit] = 2
    return bytes(marked)


def between(before, after, count):
    length = (after-before-1) % count
    return [(before+t+1) % count for t in range(length)]


def suppress(marked):
    """Erase marks determined by one preceding gap or a chain on the right."""
    a_mask = bytes(x > 0 for x in marked)
    blocks = list(runs(a_mask))
    r = len(blocks)
    b = [v-u for u, v in blocks]
    distances = [(u-blocks[i-1][1]) % len(marked) for i, (u, _) in enumerate(blocks)]
    reduced = bytearray(marked)
    restore = []
    for i, (start, _) in enumerate(blocks):
        if b[i] % 2 or not b[i-1] % 2:
            continue
        known = None
        if distances[i-1] == 1:
            known = b[(i-2) % r] > 1
        k = i
        while not b[k] % 2 and distances[k] <= 2+2*(b[k-1] == 1):
            k = (k+1) % r
        if b[k] % 2:
            assert known is None or known == (b[k] > 1)
            known = b[k] > 1
        if known is not None:
            reduced[start] = 1
            if known:
                restore.append(start)
    count = reduced.count(2)
    for start in restore:
        reduced[start] = 2
    assert reduced == marked
    return count


def decode(j, marked, c):
    size = len(c)
    a_mask = bytes(x > 0 for x in marked)
    blocks = list(runs(a_mask))
    r = len(blocks)
    b = [v-u for u, v in blocks]
    large = []
    for i, length in enumerate(b):
        nxt = (i+1) % r
        bit = marked[blocks[nxt][0]] == 2 if not b[nxt] % 2 else b[nxt] > 1
        large.append(int(not length % 2 or bit))
    assert large == [int(x > 1) for x in reversed(b)]
    gaps = [(start-blocks[i-1][1]) % size for i, (start, _) in enumerate(blocks)]
    rev = gaps[::-1]
    direct = [i for i in range(r) if b[i] > 1]
    mirror = [r-1-i for i in reversed(range(r)) if large[i]]
    assert direct == mirror
    parity = 1-j % 2
    detected = [(2*u+parity-1, 2*v+parity) for u, v in runs(c[parity::2])]
    assert len(detected) == len(direct)
    totals, forward, backward = [], [], []
    a = [0]*r
    for k, i in enumerate(direct):
        prev = direct[k-1]
        inner = between(prev, i, r)
        total = (detected[k][0]-detected[k-1][1]) % size
        g = gaps[i]+sum(1+gaps[t] for t in inner)
        back = rev[prev]+sum(1+rev[t] for t in inner)
        totals.append(total)
        forward.append(g)
        backward.append(back)
        a[i] = g-total
        assert a[i] >= 0 and a[i]+b[i] == detected[k][1]-detected[k][0]
        assert all(gaps[t] == rev[(t-1) % r] for t in inner[1:])
    for k, i in enumerate(direct):
        nxt = (k+1) % len(direct)
        assert forward[k]-backward[nxt] == totals[k]-totals[nxt]
        assert a[i] == backward[nxt]-totals[nxt]
    z = [x-y for x, y in zip(gaps, a, strict=True)]
    assert all(t > 0 for t in z) and a == a[::-1]
    assert rev == [x+y for x, y in zip(a, z[1:]+z[:1], strict=True)]
    s, big = bytearray(size), bytearray(size)
    for i, (hit, end) in enumerate(blocks):
        start = hit-a[i]
        assert start > 0 and (start-blocks[i-1][1]) % size == z[i]
        s[start:end] = bytes([1])*(end-start)
        big[start-1] = large[i]
    ends = [(a[i], b[i], int(b[i] > 1 or large[i])) for i in range(r)]
    return s, big, ends[::-1]


def check(n):
    rows = lap(n)
    size = len(rows)
    columns = list(zip(*rows, strict=True))+[(0,)*size]
    marked = [None]+[incoming(j, columns) for j in range(1, n)]+[bytes(size)]
    count = hidden = sent = 0
    for j in range(1, n):
        c = bytes(x > 0 for x in marked[j+1])
        s, big, ends = decode(j, marked[j], c)
        x, u = columns[j], columns[j+1]
        assert s == bytes(pile > 0 for pile in x)
        assert big == bytes(not current and following > 1
                            for current, following in pairwise(x+(0,)))
        visible = bytes(bool(c[t] or c[t-1] or (not u[t] and u[(t+1) % size]))
                        for t in range(size))
        gaps, amounts, expected = [], [], []
        for g, end in runs(s):
            h, a = x[g], 0
            while not columns[j-1][g+a]:
                a += 1
            keep = h > 1 or end-g > 1
            expected.append((a, h, int(keep)))
            assert visible[g:end] == bytes([keep])*(end-g)
            hidden += not keep
            count += 1
        assert ends == expected
        for g, end in runs(visible):
            start = g
            for t in range(g, end):
                if not c[t]:
                    gaps.append((t-start, start == g, t+1 == end))
                    amounts.append((x[t]-1, start == g, t+1 == end))
                    start = t+1
        assert amounts == [(v, last, first) for v, first, last in reversed(gaps)]
        sent += len(amounts)
    return (n, size, count, hidden, sum(m.count(2) for m in marked[1:]),
            sum(suppress(m) for m in marked[1:]), sent)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n period episodes silent marks reduced visible_discharges")
    for n in args.widths or range(2, 37, 2):
        if n < 2 or n % 2:
            parser.error("expected a positive even width")
        print(*check(n))
