"""Finite checks for the open strips of rank-positive-strip.md."""

from itertools import product
from typing import NamedTuple

LENGTH = 256
SITES = range(-6, 5)
CUTS = range(-6, 6)
TYPES = tuple(product(range(2), repeat=2))


class Column(NamedTuple):
    surplus: list[int]
    pile: list[int]
    left: list[int]
    right: list[int]

    def support(self):
        return [int(x > 0) for x in self.pile]

    def outgoing(self):
        return [d + x - 1 for d, x in zip(self.surplus, self.pile)]

    def join(self, other):
        return Column(*(a + b for a, b in zip(self, other)))


def center(move, change):
    middle = [9, 7, 9] if change else [7, 11, 7]
    v = [0, 1, 1, 1, 0]
    for length in middle:
        v.extend([1, 0] + [1] * length + [0, 1, 0, 1, 1, 1, 0])
    assert len(v) == 57 and v == v[::-1]
    z = 33 + 2 * move
    episodes = [(33, 2, v), (z, 1, []), (103 - 2 * z, 1, []), (z, 2, v)]
    d, x, left, right = [], [], [], []
    for gap, b, word in episodes:
        d.extend([2] * gap)
        x.extend([0] * gap)
        left.extend([1] + [0] * (gap - 2) + [1])
        right.extend([0] * gap)
        value, height = b, 2 - b
        for t, u in enumerate(word + [1] * (b - 1) + [0]):
            lbit = int(t >= len(word))
            d.append(height)
            x.append(value)
            left.append(lbit)
            right.append(u)
            value = 1 - lbit + value * u
            height += lbit
        assert value == 0 and height == 2
    assert len(d) == LENGTH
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
    return Column([d + 1 - x for d, x in zip(c.surplus, y)], y, left, right)


def successor(c):
    left = c.support()
    right = [-1] * LENGTH
    x = [0] * LENGTH
    for start, end in episodes(c.right):
        hit = next(t for t in range(start, end) if left[t % LENGTH])
        a = hit - start
        assert a in (0, 1, 5, 35, 107)
        value = c.pile[start - 1] - 1
        for t in range(start, end):
            i = t % LENGTH
            x[i] = value
            u = (0, 1, 1, 1, 0, 1)[(t - start) % 6] if t < hit else int(t < end - 1)
            right[i] = u
            value = 1 - left[i] + value * u
        assert not value
    start = c.right.index(1)
    for t in range(start - 1, start - LENGTH, -1):
        if right[t] < 0:
            right[t] = right[t + 1]
    return Column(c.outgoing(), x, left, right)


def strip(move, change):
    data = {0: center(move, change)}
    for r in range(-1, -7, -1):
        data[r] = predecessor(data[r + 1])
    for r in range(1, 5):
        data[r] = successor(data[r - 1])
    return data


def check_column(r, c, previous):
    assert min(c.surplus) == min(c.outgoing()) == 0
    assert max(c.surplus) <= 11 and max(c.outgoing()) <= 11
    if previous:
        assert previous.support() == c.left and c.support() == previous.right
        assert previous.outgoing() == c.surplus
    for t, x in enumerate(c.pile):
        d, left, right = c.surplus[t], c.left[t], c.right[t]
        nxt = (t + 1) % len(c.pile)
        y = c.pile[nxt]
        assert left in (0, 1) and right in (0, 1) and x >= 0
        if x:
            assert y == 1 - left + x * right
            assert not left or c.left[nxt]
        else:
            assert not y or left
            assert c.right[nxt] == right
            if previous:
                assert y == max(0, previous.pile[t] - 1)
        if not right:
            assert c.right[nxt] == int(x > 1)
        assert c.surplus[nxt] - d == (left if x else -y)
        if (r + t) % 2:
            assert x % 2 == left and (d - r - left) % 2 == 0
        else:
            assert (d - r) % 2 == 0 and (not x or (x % 2 and right))


def marked(c):
    """The two marked masks at one site, using two bits per letter."""
    n = len(c.pile)
    a = bytearray(x > 0 and y for x, y in zip(c.pile, c.left))
    b = bytearray(x > 0 and y for x, y in zip(c.pile, c.right))
    for start, end in episodes(c.pile):
        if not a[start]:
            hit = next(t for t in range(start, end) if a[t % n]) % n
            assert b[hit] == 1
            b[hit] += 2
            a[hit] += 2 * c.right[start]
    return bytes(a), bytes(b)


def edges(data, r):
    if r == 5:
        c = data[4]
        return c.outgoing(), list(zip(c.support(), c.right))
    c = data[r]
    return c.surplus, list(zip(c.left, c.support()))


def discharges(c):
    """Empty lengths, gains, preceding C run, and amount sent."""
    records = []
    size = len(c.pile)
    for t, x in enumerate(c.pile):
        if not x or c.right[t]:
            continue
        gamma = gains = before = after = 0
        while c.pile[t - gamma - 1] and c.right[t - gamma - 1]:
            gains += 1 - c.left[t - gamma - 1]
            gamma += 1
        while not c.pile[t - gamma - before - 1]:
            before += 1
        while not c.pile[(t + after + 1) % size]:
            after += 1
        assert before + gamma + after + 3 <= LENGTH
        records.append((before, after, gains, gamma, x - 1))
    return records


def check_reflection(data, other):
    """The mirror piece has the same type. Its following piece can vary."""
    for r in CUTS:
        d, pair = edges(data, r)
        dd, pairs = edges(other, r)
        assert d[0] == dd[0]
        mirrored = d + dd
        target = pair + pairs
        right = data[r].right + other[r].right if r < 5 else []
        for t in range(LENGTH):
            base = LENGTH + 30 - t + r
            for z in range(1, 12):
                assert (d[t] >= z) == (mirrored[base + z] >= z)
            # Check also the support emission, including the open boundary bits.
            index = base + d[t]
            count = 1 + d[t] - d[(t + 1) % LENGTH]
            assert (count == 0) == (pair[t] == (1, 1))
            if count:
                assert target[index] == pair[t]
                assert all(target[index - i] == (1, 1) for i in range(1, count))
                if r < 5:
                    if pair[t] == (0, 1):
                        assert right[index] == right[t]
                    for i in range(1, count):
                        assert right[index - i] == int(i > 1)


def check_pieces():
    pieces = {key: strip(*key) for key in TYPES}
    for data in pieces.values():
        # A further predecessor would need to send two at tick 30.
        c = data[-6]
        assert c.pile[27:32] == [8, 1, 1, 0, 2]
        assert c.left[27:30] == [0, 1, 1] and c.surplus[28] == 0
    masks = {
        key: {r: marked(c) for r, c in data.items()} for key, data in pieces.items()
    }
    prefix_lengths = (2, 2, 2, 2, 2, 2, 0, 0, 11, 12, 12)
    for r, length in zip(SITES, prefix_lengths, strict=True):
        prefix = discharges(pieces[0, 0][r])[:length]
        for data in pieces.values():
            records = discharges(data[r])
            reflected = [(b, a, g, q, p) for a, b, g, p, q in reversed(records)]
            assert prefix == records[:length]
            assert reflected == records[length:] + prefix
    for key, other in product(TYPES, repeat=2):
        data, second = pieces[key], pieces[other]
        check_reflection(data, second)
        previous = None
        for r in SITES:
            combined = data[r].join(second[r])
            check_column(r, combined, previous)
            previous = combined
            assert discharges(combined) == discharges(data[r]) + discharges(second[r])
            assert marked(combined) == tuple(
                x + y for x, y in zip(masks[key][r], masks[other][r])
            )
            if r > -6:
                for t, (a, c) in enumerate(zip(masks[key][r][0], masks[key][r - 1][1])):
                    assert a % 2 == c % 2
                    assert a < 2 or (r + t) % 2 == 0
                    assert c < 2 or (r + t) % 2 == 1
        for r in CUTS:
            index = int(r > 0)
            if key[index] == other[index]:
                assert edges(data, r)[0] == edges(second, r)[0]
                if r > -6:
                    assert masks[key][r - 1][1] == masks[other][r - 1][1]
                if r < 5:
                    assert masks[key][r][0] == masks[other][r][0]
    for r in SITES:
        print(r, max(max(data[r].surplus) for data in pieces.values()))
    codes = {
        key: bytes((a % 2) + 2 * (c % 2) for a, c in zip(words[0][0], words[0][1]))
        for key, words in masks.items()
    }
    assert len(set(codes.values())) == 4
    return codes


def check_factors(codes, p):
    q = p + 2
    size = p * q
    ticks = b"".join(
        codes[i % p == 0, i % q == 0] for i in range(-(size // 2), size // 2 + 1)
    )
    distinct = len({ticks[i * LENGTH : (i + q) * LENGTH] for i in range(size - q + 1)})
    assert distinct == size - q + 1
    print(p, q, distinct)


if __name__ == "__main__":
    print("site max_surplus")
    codes = check_pieces()
    print("p q distinct_factors")
    for k in range(1, 6):
        check_factors(codes, 2**k + 1)
