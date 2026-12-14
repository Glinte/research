"""Through paths and opposite diagonals on integer extensions of packed laps."""

from bisect import bisect_left, bisect_right
from itertools import pairwise

from rank_mask_diagonals import preceding
from rank_mask_passages import current
from rank_strip_entropy import collisions
from test_rank_block_mass import lap


def trace(rows, left, right, t):
    """Follow a single pile until it dies or transfers through right."""
    times, fluxes = [], []
    for i in range(left, right + 1):
        if i > left:
            t += 1
            while rows[t % len(rows)][i]:
                t += 1
        flux = current(rows[t % len(rows)], i)
        if flux <= 0:
            return None
        times.append(t)
        fluxes.append(flux)
    return times, fluxes


def diagonal(masks, left, right, h):
    return [preceding(masks, i, h - i) for i in range(left, right + 1)]


def mirror(rows, i, t):
    row = rows[t % len(rows)]
    return -t - len(row) + sum(row[:i])


def check_amounts(values, meetings, other, width, budget):
    loss = rises = down_steps = up_steps = 0
    for key, amounts in values.items():
        hits = meetings[key]
        assert len(hits) <= width + 1
        if len(hits) == width + 1 and all(
            len(other[hits[j]]) == width + 1 for j in range(1, width)
        ):
            assert len(set(amounts[1:])) == 1
        loss += max(0, amounts[1] - amounts[-1])
        rises += amounts[-1] > amounts[1]
        for a, b in pairwise(amounts[1:]):
            assert a - b <= 1
            down_steps += a > b
            up_steps += a < b
    assert loss <= down_steps <= budget
    assert rises <= up_steps <= budget


def check_graph(rows, left, right, paths, diagonals):
    w = right - left
    labels = sorted(diagonals)
    by_path = {t: {} for t in paths}
    by_diagonal = {h: {} for h in labels}
    for start, (ticks, f) in paths.items():
        expected = labels[
            bisect_left(labels, start + left) : bisect_right(labels, ticks[-1] + right)
        ]
        for j, t in enumerate(ticks):
            i = left + j
            h = t + i
            if h not in diagonals:
                continue
            assert j not in by_diagonal[h]
            by_path[start][j] = h
            by_diagonal[h][j] = start
            if 0 < j < w:
                g = diagonals[h]
                a = f[j + 1] - f[j]
                b = g[j + 1] - g[j]
                assert (
                    (a == -1)
                    == (b == -1)
                    == (current(rows[(t - 1) % len(rows)], i + 1) == 0)
                )
                if a > 0:
                    assert current(rows[(t + 1) % len(rows)], i - 1) == 0
        assert list(by_path[start].values()) == expected

    for hits in by_diagonal.values():
        assert [hits[j] for j in sorted(hits)] == sorted(hits.values(), reverse=True)

    budget = sum(w + 1 - len(v) for v in by_path.values())
    budget += sum(w + 1 - len(v) for v in by_diagonal.values())
    check_amounts(
        {t: f for t, (_, f) in paths.items()}, by_path, by_diagonal, w, budget
    )
    check_amounts(diagonals, by_diagonal, by_path, w, budget)


def test_through_paths():
    for n in (*range(3, 17), 23, 24):
        rows = lap(n)
        masks = list(map(collisions, rows))
        for left in range(1, n - 1):
            for right in range(left + 1, n):
                paths = {
                    t: path
                    for t in range(len(rows))
                    if (path := trace(rows, left, right, t))
                }
                # Include every possible meeting, even across the lap seam.
                hi = max((ticks[-1] + right for ticks, _ in paths.values()), default=0)
                diagonals = {
                    h: g
                    for h in range(left, hi + 1)
                    if all(g := diagonal(masks, left, right, h))
                }
                for h, g in diagonals.items():
                    times = [mirror(rows, i, h - i) for i in range(left, right + 1)]
                    assert trace(rows, left, right, times[0]) == (times, g)
                    assert all(
                        mirror(rows, i, t) + i == h for i, t in enumerate(times, left)
                    )
                for ticks, f in paths.values():
                    label = mirror(rows, left, ticks[0]) + left
                    assert diagonal(masks, left, right, label) == f
                    assert all(
                        mirror(rows, i, t) + i == label
                        for i, t in enumerate(ticks, left)
                    )
                check_graph(rows, left, right, paths, diagonals)
                check_graph(
                    rows,
                    left,
                    right,
                    {t: v for t, v in paths.items() if t % 3},
                    {h: v for h, v in diagonals.items() if h % 5},
                )


def test_saturation():
    rows = lap(16)
    masks = list(map(collisions, rows))
    paths = {h - 9: trace(rows, 9, 11, h - 9) for h in range(283, 300, 4)}
    for start, (ticks, _) in paths.items():
        assert ticks == [start, start + 3, start + 6]
    diagonals = {h: diagonal(masks, 9, 11, h) for h in (291, 295, 299)}
    assert all(all(g) for g in diagonals.values())
    assert paths[291 - 9][1] == [3, 2, 2]
    check_graph(rows, 9, 11, paths, diagonals)


def test_separated_diagonal_segments():
    values = diagonal(list(map(collisions, lap(24))), 1, 23, 47)
    assert values == [
        5,
        4,
        3,
        2,
        3,
        2,
        1,
        0,
        0,
        0,
        3,
        2,
        2,
        1,
        0,
        0,
        5,
        4,
        3,
        2,
        3,
        2,
        1,
    ]
    assert values[:7] == values[-7:]
    assert 0 in values[7:-7]
