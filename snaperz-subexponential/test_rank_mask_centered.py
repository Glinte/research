"""A four-mask window with both time margins can hide the central flux."""

from itertools import accumulate

import pytest

from arithmetic_return_family import inverse_sweep
from defect_front import front
from rank_mask_passages import current, widest
from rank_strip_entropy import collisions
from snaperz import sweep


def lap_from(x):
    assert sum(x) == len(x)
    assert all(v >= i for i, v in enumerate(accumulate(x), 1))
    rows = [x]
    while (x := inverse_sweep(x)) != rows[0]:
        rows.append(x)
    return rows


def reading(x, edge):
    return (collisions(x) >> (edge - 2)) & 15, bool(x[edge])


def first_difference(x, y, edge, step):
    for t in range(100):
        if reading(x, edge) != reading(y, edge):
            return t
        x, y = step(x), step(y)
    raise AssertionError("expected a difference within 100 steps")


@pytest.mark.parametrize(
    "edge,x,y,flux,periods,span",
    [
        (
            8,
            (2, 1, 0, 2, 0, 3, 0, 4, 0, 0, 0, 0, 1),
            (2, 1, 0, 2, 0, 3, 0, 3, 0, 0, 0, 2, 0),
            (3, 2),
            (312, 316),
            (28, 29),
        ),
        (
            9,
            (3, 1, 0, 1, 0, 3, 0, 0, 4, 0, 0, 2, 0, 0),
            (3, 1, 0, 1, 0, 3, 0, 0, 3, 0, 0, 3, 0, 0),
            (3, 2),
            (1465, 1465),
            (29, 35),
        ),
        (
            13,
            (2, 0, 2, 0, 4, 0, 0, 1, 1, 0, 2, 0, 6, 0, 0, 0, 0, 0),
            (2, 0, 2, 0, 4, 0, 0, 1, 1, 0, 2, 0, 4, 0, 0, 0, 2, 0),
            (5, 3),
            (460, 336),
            (46, 50),
        ),
    ],
)
def test_centered_flux(edge, x, y, flux, periods, span):
    n = len(x)
    assert n == len(y)
    assert (current(x, edge), current(y, edge)) == flux
    assert min(span) >= 2 * n + 1
    assert (
        tuple(first_difference(x, y, edge, f) - 1 for f in (sweep, inverse_sweep))
        == span
    )
    a, b = lap_from(x), lap_from(y)
    assert (len(a), len(b)) == periods
    if n == 14:
        # Distinct phases on a single nonpacked cycle.
        assert a[392] == y
        assert widest(a, centered=True)[0] == 1
    if n == 18:
        # Two different cycles, both in the same native sector at the center.
        assert front(x) is front(y) is None
        assert x[0] % 2 == y[0] % 2
