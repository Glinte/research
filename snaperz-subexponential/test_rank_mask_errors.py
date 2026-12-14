"""Check the charge intervals, error magnitudes and odd-width obstruction."""

from itertools import accumulate, product

from arithmetic_return_family import inverse_sweep
from rank_mask_errors import block_surplus, error_budget, static_example
from rank_strip_entropy import collisions
from snaperz import states


def independent_errors(start, steps):
    """Follow all original piles and keep the minimum size above one."""
    paths = {i: x-1 for i, x in enumerate(start) if x}
    rows = [start]
    for _ in range(steps):
        x = rows[-1]
        y = inverse_sweep(x)
        rows.append(y)
        remaining = {}
        for j, units in paths.items():
            dest = j if j+1 < len(x) and x[j+1] else j+1
            if units:
                assert dest < len(x) and y[dest] > 0
                remaining[dest] = min(units, y[dest]-1)
        paths = remaining
    return rows, tuple(paths.get(i, 0) for i in range(len(start)))


def check(row, steps):
    error, charges = error_budget(row, steps)
    rows, expected = independent_errors(row, steps)
    assert error == expected
    assert sum(error) == sum(c.mass for c in charges)
    end = 0
    for c in charges:
        assert c.left >= end
        length = c.end-c.left
        assert steps <= 2*(length-1)
        for x in rows:
            assert sum(x[c.left:c.end]) == c.mass+length
        end = c.end
    for x in (rows[0], rows[-1]):
        for k in (1, 2, 3, 5, len(row)):
            assert sum(error) <= block_surplus(x, k)+2*(k-1)*len(charges)


def test_all_rows():
    for n in range(1, 9):
        for row in states(n):
            for steps in sorted({0, 1, 2, n, 2*n-3} - {-1}):
                check(row, steps)


def test_arbitrary_windows():
    for window in product(range(4), repeat=5):
        row = window+(0,)*sum(window)
        for steps in (1, 3, 9):
            check(row, steps)


def test_attained_spans():
    for n in range(3, 25):
        row = (2,) + (1,)*(n-2) + (0,)
        errors, charges = error_budget(row, 2*n-4)
        assert sum(errors) == 1
        assert [(c.left, c.end, c.mass) for c in charges] == [(0, n-1, 1)]


def test_invisible_choices():
    group = {static_example(bits) for bits in product(range(2), repeat=6)}
    assert len(group) == 64
    start = group
    for _ in range(5):
        masks = set()
        excesses = set()
        for row in group:
            assert sum(row) == len(row)
            assert all(p >= j for j, p in enumerate(accumulate(row), 1))
            masks.add(collisions(row))
            excesses.add(tuple(max(0, v-1) for v in row))
            assert block_surplus(row, 10) == 0
        assert len(masks) == len(excesses) == 1
        group = set(map(inverse_sweep, group))
    assert group == start


def test_certified_corrections():
    from defect_front import front
    from rank_mask_errors import corrected, correction

    for n in range(2, 9):
        for row in states(n):
            x = row
            masks = [collisions(x)]
            for t in range(1, 2*n+2):
                x = inverse_sweep(x)
                masks.append(collisions(x))
                if t not in {1, 2, n, 2*n+1}:
                    continue
                code = correction(masks, x)
                assert len(code) <= 2*n
                if t == 2*n+1:
                    assert not code
                actual, lower = corrected(masks, n, code)
                assert actual == tuple(max(0, v-1) for v in x)
                if front(row) is None:
                    assert lower == x
