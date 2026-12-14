"""Check the multiplicity bound and the many-path construction."""

from collections import defaultdict
from itertools import accumulate, combinations_with_replacement
from math import comb

from arithmetic_return_family import inverse_sweep
from defect_front import front
from rank_mask_fibers import bound, path_count, supports
from rank_strip_entropy import collisions, isolated_units
from snaperz import states
from support_wave import background
from test_rank_block_mass import lap


def history(row, duration):
    rows = [row]
    for _ in range(duration + 2):
        rows.append(inverse_sweep(rows[-1]))
    return rows


def check_group(masks, units, group, paired):
    n = len(group[0])
    p = path_count(n, masks, units)
    r = n - (len(masks) - 2) // 2
    if p:
        d = n - sum(map(min, zip(*group)))
        assert p + d <= r
    cap = bound(n, masks, units, paired)
    assert len(group) <= cap
    if p > 1:
        a, b = 0, 1
        for _ in range(r):
            a, b = b, a + b
        assert cap <= (a if paired else 2 ** (r - 1))


def test_group_counts():
    for n in range(1, 9):
        for duration in sorted({0, 1, 2, n, 2 * n}):
            groups = defaultdict(list)
            for x in states(n):
                rows = history(x, duration)
                masks = tuple(map(collisions, rows))
                units = isolated_units(rows[-2])
                actual = [
                    sum(1 << i for i, v in enumerate(row) if v) for row in rows[1:-1]
                ]
                assert supports(n, masks, units) == actual
                groups[masks, units, None].append(rows[1])
                if front(x) is None:
                    assert not units
                    groups[masks, units, x[0] % 2].append(rows[1])
            for (masks, units, phase), group in groups.items():
                check_group(masks, units, group, phase is not None)


def test_packed_occurrences():
    for n in range(2, 23, 2):
        rows = lap(n)
        masks = list(map(collisions, rows))
        for duration in (0, n // 2, 2 * n):
            groups = defaultdict(list)
            for i, x in enumerate(rows):
                obs = tuple(masks[(i + t) % len(rows)] for t in range(-1, duration + 2))
                groups[obs, i % 2].append(x)
            for (obs, _), group in groups.items():
                check_group(obs, 0, group, True)


def test_many_paths():
    for r in range(1, 4):
        for duration in (0, 1, 18, 37):
            n = 5 * r + 6 + (duration + 1) // 2
            sites = [3 * a + j for a in range(1, r + 1) for j in (1, 2)]
            group = []
            key = None
            for extra in combinations_with_replacement(sites, 2 * r):
                row = [background(n - 2 * r + 1, 0, i) for i in range(n)]
                for i in extra:
                    row[i] += 1
                assert sum(row) == n
                assert all(x >= i for i, x in enumerate(accumulate(row), 1))
                rows = history(tuple(row), duration)
                obs = tuple(map(collisions, rows)), isolated_units(rows[-2])
                if key is None:
                    key = obs
                assert key == obs
                group.append(rows[1])
            assert len(set(group)) == comb(4 * r - 1, 2 * r - 1)
            assert path_count(n, *key) >= 2 * r
            check_group(*key, group, False)
