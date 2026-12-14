"""Cross-check period lifting against direct queue orbits and rotations."""

from itertools import product
from math import gcd, prod

import pytest

from rank_section_lift import _orbit_order, block_period, rotations
from rank_section_linear import EndpointWord
from test_rank_section_linear import sections


@pytest.mark.parametrize(
    ("h", "jump", "seed", "m", "order"),
    [(3, 1, "1001001001", 129, 3), (4, 2, "1" * 13, 75, 4)],
)
def test_block_period(h, jump, seed, m, order):
    initial = tuple(map(int, seed))
    rules = [m]
    for i in range(141):
        expected = order // gcd(order, 2**i)
        if i in (0, 1, 2, 140):
            assert block_period(h, jump, initial, rules) == expected
        rules.append((i, i))


def test_invalid_continuation():
    q = (1, 1, 1, 1, 0)
    assert EndpointWord(4, 2, q, [78]).final == (1, 0, 1, 1, 1)
    with pytest.raises(ValueError):
        block_period(4, 2, q, [78])


def test_small_orbits():
    for h, jump, s in product((3, 4), (1, 2), range(2, 7)):
        moves = {q: sections(h, jump, q) for q in product((0, 1), repeat=s)}
        for q, choices in moves.items():
            for m in choices:
                current = q
                seen = set()
                while current not in seen and m in moves[current]:
                    seen.add(current)
                    current = moves[current][m][1]
                if current == q:
                    assert block_period(h, jump, q, [m]) == len(seen)
                else:
                    assert current not in seen
                    with pytest.raises(ValueError):
                        block_period(h, jump, q, [m])


def test_orbit_order():
    # Test the polynomial reduction branch, where the order exceeds the rank.
    for lengths in [(3, 5, 7), (4, 9, 25), (2, 3, 5, 7, 11, 13)]:
        n = sum(lengths) + 1
        matrix = [[0] * n for _ in range(n)]
        start = [0] * n
        i = 0
        for m in (*lengths, 1):
            start[i] = 1
            for k in range(m):
                matrix[i + k][i + (k + 1) % m] = 1
            i += m
        assert _orbit_order(matrix, start, 257) == prod(lengths)


def test_rotations():
    lengths = [79, 83, 89, 97, 101, 103, 107]
    initial = []
    expected = []
    for m in lengths:
        longs = 219 - 2 * m
        expected.append((4,) * (m - longs) + (6,) * longs)
        initial.extend([1] + [0] * (m - longs - 1) + [1] * longs)
    initial.append(1)
    assert len(initial) == 660
    assert rotations(4, 2, initial, lengths) == (expected, 63009974049301)
    initial[0] = 0
    with pytest.raises(ValueError):
        rotations(4, 2, initial, lengths)


def test_rotation_matches_lift():
    # A short last gap rotates to the front, then returns after m sections.
    q = (1,) * 69 + (0,) * 6 + (1,)
    assert rotations(4, 2, q, [75])[1] == block_period(4, 2, q, [75]) == 75
