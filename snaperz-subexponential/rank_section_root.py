"""A rooted open prefix carrying the regular masks. See rank-section-root.md."""

from fractions import Fraction
from itertools import accumulate, pairwise

from rank_section_capacity import BASES, certificate, kinds, matrix

WIDTH = 63
JOIN = 60362
MAX_EXCESS = 256
PERIOD = 468


def lower_test(step):
    """The lower rate certificate still works with all excesses bounded."""
    base = Fraction(BASES[step][0])
    v = certificate(step, False)
    for i, row in enumerate(matrix(step, False)):
        kind = kinds(step)[i]
        end = kind.minimum if kind.fixed else MAX_EXCESS
        weight = sum(base ** (-466 - c) for c in range(kind.minimum, end + 1, step))
        assert weight * sum(a * b for a, b in zip(row, v, strict=True)) > v[i]


def advance(x, right):
    """Inverse gates on the retained prefix with the supplied next-site support."""
    y = list(x)
    if y[-1]:
        y[-1] = y[-1] + 1 if right else 1
    for i in range(len(x) - 1, 0, -1):
        if y[i - 1]:
            if y[i]:
                y[i - 1] += 1
                y[i] -= 1
            else:
                y[i], y[i - 1] = y[i - 1] - 1, 1
    return tuple(y)


def connector(n=65536):
    """A fixed program from the packed root through the first dense section."""
    assert n >= 65536
    x = (n,) + (0,) * (WIDTH - 1)
    right = 0
    seed = 3728480095
    yield x, right
    for t in range(JOIN):
        y = advance(x, right)
        if x[-1]:
            if not right:
                right = int(x[-1] > 1)
            elif (t + WIDTH) % 2 == 0 and t + 1 < JOIN:
                seed = (1664525 * seed + 1013904223) % 2**32
                right = int((seed >> 8) % 100 < 89)
        x = y
        yield x, right


def marks(excesses, blocks, step):
    """One leading section, the requested loop, then constant sections."""
    assert len(excesses) == len(blocks) + 1
    assert excesses[0] == excesses[-1] == 2
    assert all(1 <= c <= MAX_EXCESS and c % step == 0 for c in excesses)
    assert blocks and blocks[0][0] and blocks[-1][-1]
    holes = {452}
    s = PERIOD
    for j, bits in enumerate(blocks):
        assert len(bits) == 435 and set(bits) <= {0, 1}
        assert bits[0] == blocks[j - 1][-1]
        c, b = excesses[j : j + 2]
        z = [i for i, bit in enumerate(bits) if not bit]
        assert all(i % step == 0 for i in z)
        assert all(v - u >= 3 for u, v in pairwise([-c, *z, 434 + b]))
        holes.update(s + 16 + i for i in z if i)
        holes.add(s + 450 + b)
        s += 466 + b
    return holes, s


def continuation(start, excesses, blocks, step):
    """Stream through the loop and two equal periods of the steady continuation."""
    holes, s = marks(excesses, blocks, step)
    x = start
    for t in range(s + (WIDTH + 2) * PERIOD):
        mark = t + WIDTH - 17
        empty = mark in holes if mark < s else (mark - s) % PERIOD == 452
        yield x, int(not empty)
        x = advance(x, not empty)


def check_reflection(rows):
    """Check all ranks simultaneously on one cyclic steady section."""
    assert len(rows) == PERIOD
    masses = [tuple(accumulate(x)) for x in rows]
    for t, row in enumerate(masses):
        for i, h in enumerate(row):
            u = (451 - t + h) % PERIOD
            assert masses[u - 1][i] >= h >= masses[u][i]
