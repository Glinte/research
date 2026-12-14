"""Check the positive-a gap decoder against literal even-width packed laps.

An episode is [start, end), with its final A run on [hit, end). P
selects episodes with start < hit. Gap lists are cyclic.
"""

import argparse
from itertools import pairwise
from typing import NamedTuple

from snaperz import sweep


def lap(n):
    rows = [(n,) + (0,) * (n - 1)]
    while (row := sweep(rows[-1])) != rows[0]:
        rows.append(row)
    return rows[:1] + rows[:0:-1]


def runs(bits):
    end = 0
    while (start := bits.find(1, end)) >= 0:
        end = bits.find(0, start)
        if end == -1:
            end = len(bits)
        yield start, end


class Episode(NamedTuple):
    start: int
    hit: int
    end: int  # exclusive


def split_marks(j, edge, previous, current):
    """Decode a single bit on the edge between sites j-1 and j."""
    packed = bytes(x or y for x, y in zip(previous, current))
    assert all(not bit or edge[t] for t, bit in enumerate(packed))
    first = bytes(bit and (j + t) % 2 == 0 for t, bit in enumerate(packed))
    second = bytes(bit and (j + t) % 2 == 1 for t, bit in enumerate(packed))
    assert first == previous and second == current
    return first, second


def read_left(j, left, mark, previous):
    """Use only the incident A edge, including the marks from both ends."""
    sender = bytearray(len(left))
    if j == 1:
        sender[:] = b"\1" * len(left)
    else:
        for g, s, e in read_right(j - 1, left, previous):
            if g < s:
                sender[g:e] = b"\1" * (e - g)
    blocks = list(runs(left))
    last = blocks[-1][1] - len(left)
    gap, length, birth, gamma = [], [], [], []
    for hit, end in blocks:
        b = end - hit
        gap.append(hit - last)
        length.append(b)
        birth.append(mark[hit] if b % 2 == 0 else b > 1)
        # A is also the preceding site's C. Its positive gamma entries
        # are exactly these runs, with a mark inside a P drop run.
        assert previous.count(1, hit, end) <= 1
        gamma.append((b, sender[hit], previous.find(1, hit, end) >= 0))
        last = end
    return blocks[0][0], gap, length, birth, gamma[::-1]


def read_right(j, right, mark):
    """Locate nonsingletons on C alone, then use its marks to recover a."""
    visible = []
    parity = 1 - j % 2
    for i, k in runs(right[parity::2]):
        start = 2 * i + parity - 1
        end = 2 * k + parity
        assert 0 < start < end <= len(right)
        hit = mark.find(1, start, end)
        if hit < 0:
            hit = start
        visible.append(Episode(start, hit, end))
    return visible


def sole_discharges(right, mark, visible):
    """Keep only C marks in episodes whose sole discharge is the drop."""
    reduced = bytearray(len(right))
    for g, s, e in visible:
        if s > g and right.count(0, g, e) == 1:
            reduced[s] = 1
    records = []
    for g, _, e in visible:
        mid = [t for t in range(g, e - 1) if not right[t]]
        if mid:
            # Elapsed time through the last nonfinal discharge, first
            # gain and the list of gains internal to the two endpoints.
            records.append(
                (
                    g,
                    mid[-1] - g + 1,
                    mid[0] - g,
                    tuple(y - x - 1 for x, y in pairwise(mid)),
                )
            )
        elif (s := reduced.find(1, g, e)) >= 0:
            records.append((g, s - g, 0, None))
    restored = bytearray(len(right))
    for (g, elapsed, _, inside), (_, _, gain, opposite) in zip(
        records, reversed(records)
    ):
        assert (inside is None and opposite is None) or (
            inside is not None and opposite is not None and inside[::-1] == opposite
        )
        restored[g + elapsed + gain] = 1
    assert restored == mark
    return sum(reduced)


def between(selected, size):
    """For each P, list interior indices up to the following P, cyclically."""
    for i, start in enumerate(selected):
        end = selected[(i + 1) % len(selected)]
        stop = end if end > start else end + size
        yield start, [v % size for v in range(start + 1, stop)], end


def right_gaps(visible, period):
    selected = [i for i, (g, s, _) in enumerate(visible) if g < s]
    for p, inner, q in between(selected, len(visible)):
        elapsed = visible[q].start - visible[p].end + period * (p >= q)
        yield elapsed - sum(visible[i].end - visible[i].hit - 1 for i in inner)


def decode_gaps(r, b, h, gaps):
    """Align the three scalar readings without the original support word."""
    selected = [i for i, length in enumerate(b) if length % 2 == 0]
    assert selected == [i for i, value in enumerate(h) if value % 2 == 0]
    count = len(b)
    a = [0] * count
    reverse_a = [0] * count
    reverse = r[::-1]
    assert len(gaps) == len(selected)
    for (p, inner, q), total in zip(between(selected, count), gaps):
        forward = r[q] + sum(1 + r[i] for i in inner)
        backward = reverse[p] + sum(1 + reverse[i] for i in inner)
        a[q] = forward - total
        reverse_a[p] = backward - total
        assert a[q] > 0 and reverse_a[p] > 0
        for i in inner[1:]:
            assert (b[i] > 1) == (h[i - 1] > 1)
    assert a == reverse_a
    z = [d - prefix for d, prefix in zip(r, a)]
    assert all(length > 0 for length in z)
    for (p, inner, q), total in zip(between(selected, count), gaps):
        assert total == len(inner) + sum(z[i] for i in inner) + z[q]
        assert reverse[p] == z[(p + 1) % count] + a[p]
        assert [reverse[i] for i in inner] == [z[i] for i in (inner + [q])[1:]]
    return z, a


def sparse_marks(left_mark, right, visible, actual, b, h, u):
    """Keep A marks only between consecutive selected episodes."""
    sparse = bytearray(len(left_mark))
    for i, (g, s, _) in enumerate(actual):
        if g < s and b[i - 1] % 2 == 0:
            sparse[s] = left_mark[s]
    chosen = [i for i, (g, s, _) in enumerate(actual) if g < s]
    kept = [i for i, (g, s, _) in enumerate(visible) if g < s]
    for (p, inner, q), (i, seen, j) in zip(
        between(chosen, len(b)), between(kept, len(visible)), strict=True
    ):
        # Two readings of the same additional digit in the addition.
        flag = right[visible[i].hit - 1] and not seen
        assert sparse[actual[q].hit] == flag
        carry = bool(inner and h[inner[-1]] > 1)
        assert u[q] == flag + carry == right[visible[j].start]
        assert (u[q] - flag) == carry
        # Match the nonunit lengths to their ordinary episode ordinals.
        if inner:
            assert b[p] % 2 == b[q] % 2 == 0
            assert [v.end - v.hit for v in (visible[t] for t in seen)] == [
                b[t] for t in inner if b[t] > 1
            ]
    return sum(sparse)


def reconstruct(period, anchor, z, a, b, h, u):
    """Return S and A everywhere and (U, next U) outside the P episodes."""
    support = bytearray(period)
    mask = bytearray(period)
    outside = [None] * period
    origin = anchor - a[0] - z[0]
    t = origin
    for i in range(len(b)):
        for _ in range(z[i]):
            outside[t % period] = u[i], u[i]
            t += 1
        for k in range(a[i] + b[i]):
            support[t % period] = 1
            mask[t % period] = k >= a[i]
            if not a[i]:
                after = k + 2 < b[i] if k + 1 < b[i] else h[i] > 1
                outside[t % period] = k + 1 < b[i], after
            t += 1
    assert t == origin + period
    return support, mask, outside


def check(n):
    rows = lap(n)
    period = len(rows)
    assert period % 2 == 0
    support = bytes(bool(row[1]) for row in rows)
    left = support
    previous = bytes(period)
    selected = b"\1" * period
    fresh = set()
    count = positive = marked = flagged = gaps = sparse = sole = 0
    for j in range(1, n):
        neighbor = bytes(j + 1 < n and row[j + 1] > 0 for row in rows)
        right = bytes(x and y for x, y in zip(support, neighbor))
        actual = [Episode(g, left.index(1, g, e), e) for g, e in runs(support)]
        left_mark, right_mark = bytearray(period), bytearray(period)
        for g, s, e in actual:
            assert (g < s) == ((e - s) % 2 == 0)
            if g < s:
                left_mark[s] = neighbor[g]
                right_mark[s] = 1
                assert right[s]
        first, second = split_marks(j, left, previous, left_mark)
        anchor, r, b, u, incoming = read_left(j, left, second, first)
        assert incoming == [
            (rows[g][j], selected[g - 1], g - 1 in fresh) for g, _, _ in actual
        ]
        h = [x for x, _, _ in incoming]
        visible = read_right(j, right, right_mark)
        sole += sole_discharges(right, right_mark, visible)
        assert visible == [v for v in actual if v.end - v.start > 1]
        totals = list(right_gaps(visible, period))
        z, a = decode_gaps(r, b, h, totals)
        sparse += sparse_marks(left_mark, right, visible, actual, b, h, u)
        assert a == [s - g for g, s, _ in actual]
        assert b == [e - s for _, s, e in actual]
        assert u == [neighbor[g] for g, _, _ in actual]
        assert z == [
            g - actual[i - 1].end + period * (i == 0)
            for i, (g, _, _) in enumerate(actual)
        ]
        got, hits, outside = reconstruct(period, anchor, z, a, b, h, u)
        assert got == support and hits == left
        expected = list(zip(neighbor, neighbor[1:] + neighbor[:1]))
        selected = bytearray(period)
        fresh = set()
        for g, s, e in actual:
            if g < s:
                assert right[s - 1] == neighbor[e % period]
                selected[g:e] = b"\1" * (e - g)
                expected[g:e] = [None] * (e - g)
                fresh.add(right.index(0, g, e))
        assert outside == expected

        count += len(actual)
        positive += sum(right_mark)
        marked += sum(left_mark)
        flagged += sum(bit for _, _, bit in incoming)
        gaps += sum(
            len(inner) >= 2
            for _, inner, _ in between([i for i, x in enumerate(a) if x], len(a))
        )
        previous, left, support = right_mark, right, neighbor
    assert not any(previous) and not any(left)
    return n, period, count, positive, marked, flagged, gaps, sparse, sole


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    print(
        "n period episodes P A_marks fresh_P_births gaps_w_ge_2 sparse_A_marks sole_C_marks"
    )
    for width in parser.parse_args().widths or range(2, 37, 2):
        if width < 2 or width % 2:
            parser.error("expected positive even widths")
        print(*check(width))
