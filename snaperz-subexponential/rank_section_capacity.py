"""Section mask counts and prescribed moving holes. See rank-section-capacity.md."""

from fractions import Fraction
from functools import cache
from itertools import pairwise
from typing import NamedTuple


class Kind(NamedTuple):
    occupied: int
    minimum: int
    fixed: bool
    margin: int


def kinds(step):
    """The last kind has no outgoing or incoming regular words."""
    assert step in (1, 2)
    first = (Kind(1, 1, True, 2),) if step == 1 else ()
    return (
        *first,
        Kind(1, 2, False, step),
        Kind(0, 2 + step, False, 2 + step),
        Kind(0, 2, True, 0),
    )


@cache
def spaced(width, step):
    """Subsets in [0,width) of multiples of step, separated by at least 3."""
    if width <= 0:
        return 1
    return spaced(width - step, step) + spaced(width - step - 2, step)


def internal(step):
    """All candidates satisfying the period-two rule on internal gaps."""

    @cache
    def suffix(z, two_ago, last):
        counts = [int(z == 434), int(z != 434)]
        for gap in range(2, 435 - z, step):
            flag = int(gap == 2)
            if two_ago != -1 and flag != two_ago:
                continue
            x, y = suffix(z + gap, last, flag)
            counts[0] += x
            counts[1] += y
        return counts

    rows = [suffix(0, -1, -1), [0, 1]]
    for z in range(step, 435, step):
        x, y = suffix(z, -1, -1)
        rows[1][0] += x
        rows[1][1] += y
    return rows


def matrix(step, upper):
    full = internal(step)
    types = kinds(step)
    if not upper:
        types = types[:-1]
    result = []
    for left in types:
        row = []
        for right in types:
            a, b = left.margin, right.margin
            count = spaced(435 - a - b, step) if a and b else 0
            if upper:
                p, q = left.occupied, right.occupied
                unrestricted = spaced(
                    435 - (step + 2 * (1 - p)) - (step + 2 * (1 - q)), step
                )
                extra = full[p][q] - unrestricted
                assert extra >= 0
                count += extra + 100000  # also allow all masks with at most two holes
            row.append(count)
        result.append(row)
    return result


# First number is the strict lower test, second the strict upper test.
BASES = {1: ("1.42968412400", "1.42968412405"), 2: ("1.25240900607", "1.25240900610")}


def certificate(step, upper):
    """Find a positive rational witness vector and check a strict inequality."""
    z = Fraction(BASES[step][int(upper)])
    rows = matrix(step, upper)
    weights = [
        z ** (-466 - a.minimum) / (1 if a.fixed else 1 - z ** (-step))
        for a in kinds(step)
    ]

    def multiply(vector):
        return [
            weights[i] * sum(p * q for p, q in zip(row, vector, strict=True))
            for i, row in enumerate(rows)
        ]

    # Rounding keeps the intermediate fractions short. Only the final
    # componentwise comparison certifies the bound.
    v = [1] * len(rows)
    for _ in range(10):
        w = multiply(v)
        v = [max(1, round(10**32 * x / w[0])) for x in w]
    test = multiply(v)
    assert all(x < y if upper else x > y for x, y in zip(test, v, strict=True))
    return v


def construct(excesses, blocks, step):
    """Realize regular section data from an initial c=2, with both end bits one."""
    assert step in (1, 2) and len(excesses) == len(blocks) + 1
    assert excesses[0] == excesses[-1] == 2 and all(
        c > 0 and c % step == 0 for c in excesses
    )
    assert blocks and blocks[0][0] and blocks[-1][-1]
    holes = set()
    k = 0
    for j, bits in enumerate(blocks):
        c, b = excesses[j : j + 2]
        assert len(bits) == 435 and set(bits) <= {0, 1}
        assert bits[0] == blocks[j - 1][-1]
        z = [i for i, x in enumerate(bits) if not x]
        assert all(i % step == 0 for i in z)
        positions = [-c, *z, 434 + b]
        assert all(y - x >= 3 for x, y in pairwise(positions))
        holes.update(k + 16 + i for i in z if i)
        holes.add(k + 450 + b)
        k += 466 + b
    n = 3 * k + 72
    if step == 1 and n % 2 == 0:
        n += 1
    row = [18] + [0] * 16
    row.extend(0 if t in holes else 3 - int(t - 1 in holes) for t in range(k + 18))
    row.extend([0, n - sum(row)])
    row.extend([0] * (n - len(row)))
    return tuple(row)


if __name__ == "__main__":
    for m in (1, 2):
        for bound in (False, True):
            print(m, BASES[m][int(bound)], certificate(m, bound))
