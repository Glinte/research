"""Finite checks for the five 90-tick pieces in rank-sole-strip.md."""

from itertools import product
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

# Reuse the local update, parity, contact and discharge-list tests.
base = run_path(str(Path(__file__).with_name("rank-column-left-check.py")))
Column = base["Column"]
timing, reflect = base["timing"], base["reflect"]
LENGTH = 90
SITES = range(-6, 5)
CUTS = range(-6, 6)
P = ((0, 0), (5, 0))
Q = ((7, 2), (7, 4))
R = (5, 2)
TYPES = P + Q + (R,)
MIRROR = {P[0]: P[0], P[1]: P[1], Q[0]: Q[1], Q[1]: Q[0], R: R}


def center(a, early):
    v = [1] * a
    if early:
        v[early] = 0
    episodes = [
        (9 - a, 9 - a, v),
        (2, 10, [1, 1, 1, 1, 0]),
        (2, 2, [0, 1, 1, 1, 0]),
        (10, 2, [0, 1, 1, 1, 1]),
    ]
    d, x, left, right = [], [], [], []
    height = 10
    for b, h, word in episodes:
        hits = word + [1] * (b - 1) + [0]
        d.extend([height] * 13)
        x.extend([0] * 13)
        left.extend([1] + [0] * 11 + [1])
        right.extend([hits[0]] * 13)
        value = h
        height -= h
        for t, u in enumerate(hits):
            bit = int(t >= len(word))
            d.append(height)
            x.append(value)
            left.append(bit)
            right.append(u)
            value = 1 - bit + value * u
            height += bit
        assert value == 0
    assert height == 10 and len(x) == LENGTH
    return Column(d, x, left, right)


def episodes(values):
    for start, bit in enumerate(values):
        if bit and not values[start - 1]:
            end = start + 1
            while values[end % len(values)]:
                end += 1
            assert end - start + 2 <= LENGTH
            yield start, end


def predecessor(c):
    y = [0] * LENGTH
    for start, end in episodes(c.pile):
        y[start - 1] = c.pile[start] + 1
        after = c.pile[(end + 1) % LENGTH]
        for t in range(start, end):
            i = t % LENGTH
            if c.left[i]:
                y[i] = 1 + min(after, t - start)
        if not after:
            y[end % LENGTH] = 1
    right = c.support()
    left = []
    for t, value in enumerate(y):
        nxt = y[(t + 1) % LENGTH]
        if value:
            left.append(1 + value * right[t] - nxt)
        else:
            left.append(int(bool(y[t - 1] or nxt)))
    return Column([d + 1 - x for d, x in zip(c.prefix, y)], y, left, right)


def successor(c, r, early):
    zeros = {t - 4 if t >= 20 else t for t in base["RIGHT_ZEROS"][r]}
    if early:
        zeros.add(13 + early - r)
    u = [int(t not in zeros) for t in range(LENGTH)]
    left = c.support()
    x = [0] * LENGTH
    start = c.right.index(0)
    for k in range(LENGTH):
        t = (start + k) % LENGTH
        x[(t + 1) % LENGTH] = (
            1 - left[t] + x[t] * u[t] if x[t] else max(0, c.pile[t] - 1)
        )
    return Column(c.outgoing(), x, left, u)


def strip(a, early):
    data = {0: center(a, early)}
    for r in range(-1, -7, -1):
        data[r] = predecessor(data[r + 1])
    for r in range(1, 5):
        data[r] = successor(data[r - 1], r, early)
    return data


class Readings(NamedTuple):
    marked_a: bytes
    plain_c: bytes
    sole: bytes
    parity: bytes
    early: bytes


def read(c):
    n = len(c.pile)
    left = bytearray(x > 0 and y for x, y in zip(c.pile, c.left))
    right = bytes(x > 0 and y for x, y in zip(c.pile, c.right))
    sole = bytearray(n)
    parity, early = [], []
    for start, end in episodes(c.pile):
        hit = next(t for t in range(start, end) if left[t % n])
        b = end - hit
        many = any(not right[t % n] for t in range(start, end - 1))
        assert (hit > start) == (b % 2 == 0)
        if hit > start:
            assert right[hit % n]
            left[hit % n] += 2 * right[start]
            sole[hit % n] = not many
        if b > 1:
            parity.append(b % 2)
            early.append(
                next(t for t in range(start, end) if not right[t % n]) == start + 2
            )
    return Readings(bytes(left), right, bytes(sole), bytes(parity), bytes(early))


def edge(data, r):
    if r == 5:
        c = data[4]
        return c.outgoing(), list(zip(c.support(), c.right))
    c = data[r]
    return c.prefix, list(zip(c.left, c.support()))


def check_mirror(data, mirror, preceding):
    """The target lies in the mirrored piece or the piece before it."""
    for r in CUTS:
        d, pair = edge(data, r)
        a, first = edge(preceding, r)
        b, second = edge(mirror, r)
        target, bits = a + b, first + second
        assert d[0] == a[0] == b[0] and min(d) == 0 and max(d) <= 41
        right = preceding[r].right + mirror[r].right if r < 5 else []
        for t in range(LENGTH):
            origin = LENGTH + 24 - t + r
            for z in range(1, 42):
                assert (d[t] >= z) == (target[origin + z] >= z)
            index = origin + d[t]
            count = 1 + d[t] - d[(t + 1) % LENGTH]
            assert (count == 0) == (pair[t] == (1, 1))
            if count:
                assert bits[index] == pair[t]
                assert all(bits[index - i] == (1, 1) for i in range(1, count))
                if r < 5:
                    if pair[t] == (0, 1):
                        assert right[index] == data[r].right[t]
                    for i in range(1, count):
                        assert right[index - i] == int(i > 1)


def check_visible(data):
    """Check the drop triples and the locality of the hidden-gap query."""
    first = ((9, -1, -1), (4, -1, -1), (2, 5, 4), (2, 3, 2), (4, 5, 2))
    for key, expected in zip(TYPES, first, strict=True):
        for c in data[key].values():
            assert any(
                0 < g < end < LENGTH and (c.pile[g] > 1 or end - g > 1)
                for g, end in episodes(c.pile)
            )
        c = data[key][0]
        drops = [
            (before, run, sent) for after, before, _, run, sent in timing(c) if after
        ]
        triples = []
        for (g, end), (sole, run, sent) in zip(episodes(c.pile), drops, strict=True):
            assert c.pile[g] > 1
            b = sum(c.left[g:end])
            triples.append((b, -1, -1) if sole else (b, run, sent))
        assert triples == [expected, (2, 1, 0), (2, 1, 0), (10, 13, 4)]


def check_pieces():
    data = {key: strip(*key) for key in TYPES}
    check_visible(data)
    for piece in data.values():
        c = piece[-6]
        assert c.pile[39:50] == [2] + [1] * 8 + [0, 8]
        assert c.prefix[40] == 0 and c.left[40] == 1
    lengths = (10, 4, 13, 10, 10, 4, 7, 4, 4, 4, 2)
    for r, size in zip(SITES, lengths, strict=True):
        records = {key: timing(data[key][r]) for key in TYPES}
        common = reflect(records[P[0]])[:size]
        for key in TYPES:
            assert reflect(records[key]) == common + records[MIRROR[key]][:-size]
            assert records[key][-size:] == common

    for key, other in product(TYPES, repeat=2):
        check_mirror(data[key], data[MIRROR[key]], data[other])
        previous = None
        for r in SITES:
            a, b = data[key][r], data[other][r]
            c = base["join"](a, b)
            base["check"](r, c)
            if previous:
                assert previous.outgoing() == c.prefix
                assert previous.support() == c.left and previous.right == c.support()
                for t, x in enumerate(c.pile):
                    if not x:
                        assert c.pile[(t + 1) % len(c.pile)] == max(
                            0, previous.pile[t] - 1
                        )
            previous = c
            assert timing(c) == timing(a) + timing(b)
            for after, before, _, gamma, _ in timing(c):
                assert before + gamma + after + 3 <= LENGTH
            assert read(c) == tuple(x + y for x, y in zip(read(a), read(b)))
            if key in P and other in P:
                if r > 0:
                    assert a == b
                if r == 0:
                    assert a.outgoing() == b.outgoing() and a.right == b.right
            if key[0] == other[0]:
                if r < 0:
                    assert a == b
                if r == 0:
                    assert a.prefix == b.prefix and a.left == b.left
    return {key: read(data[key][0]) for key in TYPES}


def codes(words):
    assert words[R].marked_a == words[P[1]].marked_a
    for key in (*P, R):
        assert words[key].sole == bytes(18) + bytes([key == P[1]]) + bytes(71)
    signals = {}
    for m, c in product(range(2), repeat=2):
        triple = (words[Q[c]], words[P[m]], words[Q[1 - c]])
        signals[m, c] = Readings(*(b"".join(field) for field in zip(*triple)))
    outputs = {}
    for (m, c), signal in signals.items():
        assert signal.marked_a == signals[m, 0].marked_a
        assert signal.plain_c == signals[0, c].plain_c
        assert signal.sole == signals[m, 0].sole
        assert signal.parity == signals[m, 0].parity
        assert signal.early == signals[0, c].early
        assert len(signal.parity) == len(signal.early) == 12
        outputs[m, c] = (
            bytes(x + 2 * y for x, y in zip(signal.plain_c, signal.sole)),
            bytes(x + 2 * y for x, y in zip(signal.parity, signal.early)),
        )
    for projection in zip(*outputs.values()):
        assert len(set(projection)) == 4
    return outputs


def check_factors(outputs, words, p):
    q = p + 2
    n = p * q
    types = [outputs[i % p == 0, i % q == 0] for i in range(-(n // 2), n // 2 + 1)]
    for blocks, width in zip(zip(*types), (270, 12)):
        word = b"".join(blocks)
        distinct = len({word[i * width : (i + q) * width] for i in range(n - q + 1)})
        assert distinct == n - q + 1
    centers = range(-(n // 2), n // 2 + 1)
    marker = b"".join(
        words[R if i % q == 0 else P[int(i % p != 0)]].sole for i in centers
    )
    count = len({marker[i * 90 : (i + 2 * q) * 90] for i in range(n - 2 * q + 1)})
    assert count == n - 2 * q + 1
    print(p, q, distinct, count)


if __name__ == "__main__":
    words = check_pieces()
    outputs = codes(words)
    print("p q factors_on_each_clock marker_only")
    for k in range(1, 6):
        check_factors(outputs, words, 2**k + 1)
