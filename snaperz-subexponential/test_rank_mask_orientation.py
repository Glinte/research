"""Finite three-tick test for resolving a simultaneous complement."""

from itertools import product


def advance(row):
    return tuple(
        1 - bool(a) + b * bool(c) if b else a - bool(a)
        for a, b, c in zip(row[:-2], row[1:-1], row[2:], strict=True)
    )


def central(row):
    mid = len(row) // 2
    return int(bool(row[mid - 1] and row[mid]))


def readings(size):
    # Six cells on the initial row determine one edge on all three ticks.
    transitions = {}
    for row in product(range(4), repeat=6):
        second = advance(row)
        transitions[row] = (
            row[1:],
            central(row),
            central(second),
            central(advance(second)),
        )
    states = {(row, 0, 0, 0) for row in product(range(4), repeat=5)}
    for _ in range(size):
        following = set()
        for row, a, b, c in states:
            for digit in range(4):
                tail, x, y, z = transitions[(*row, digit)]
                following.add((tail, 2 * a + x, 2 * b + y, 2 * c + z))
        states = following
        yield {(a, b, c) for _, a, b, c in states}


def test_orientation():
    for length, patterns in enumerate(readings(6), 1):
        if length < 5:
            continue
        ones = (1 << length) - 1
        conflicts = sum(
            (a ^ flag, b ^ ones, c) in patterns
            for a, b, c in patterns
            for flag in (0, ones)
        )
        assert (len(patterns), conflicts) == ((448, 2) if length == 5 else (1114, 0))


def test_blocks():
    for n in range(30, 75):
        for h in range(1, n):
            sign = 1 if h + 14 < n else -1
            first = [h + sign * i for i in range(2, 8)]
            second = [h + sign * i for i in range(9, 15)]
            assert all(1 <= i < n and 2 <= abs(i - h) <= 14 for i in first + second)
            assert all(2 <= abs(i - j) <= 14 for i, j in product(first, second))
