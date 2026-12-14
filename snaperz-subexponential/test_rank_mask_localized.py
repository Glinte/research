"""A first disagreement need not reach a third edge in bounded time."""

from itertools import accumulate

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


def row(k, b, c):
    x = (k + 2,) + (1,) * k + (b, c, 1, 1, 0, 2) + (1,) * (k + 12) + (0,) * (k + 7)
    assert sum(x) == len(x) == 3 * k + 26
    assert all(mass >= i for i, mass in enumerate(accumulate(x), 1))
    assert x[0] % 2 == x[-1] == 0
    assert all(
        (u == 0 and v % 2 == 0) or (u % 2 == v % 2 == 1)
        for u, v in zip(x[1::2], x[2::2])
    )
    return x


def test_confined_disagreement():
    for k in (12, 14, 20, 50, 100):
        l = k + 4
        for direction, step, count in ((-1, sweep, k), (1, inverse_sweep, k + 9)):
            x, y = row(k, 3, 5), row(k, 5, 3)
            for d in range(count + 1):
                t = direction * d
                a, b = list(map(bool, x)), list(map(bool, y))
                supports = {i for i in range(len(x)) if a[i] != b[i]}
                masks = {
                    i for i in range(1, len(x)) if a[i - 1] * a[i] != b[i - 1] * b[i]
                }
                assert supports == ({l + 1} if 5 <= t <= 8 else set())
                expected = {l + 2} if 5 <= t <= 8 else set()
                if t == 8:
                    expected.add(l + 1)
                assert masks == expected
                x, y = step(x), step(y)
