"""Check delay examples and the two uses of collision bits on full laps."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from arithmetic_return_family import inverse_sweep

offset = run_path(str(Path(__file__).with_name("rank-support-offset.py")))
lap = offset["lap"]
Site = offset["Site"]


def period(word):
    return next(d for d in range(1, len(word) + 1) if word[:-d] == word[d:])


def masks(rows, j):
    ordinary = bytes(row[j - 1] > 0 and row[j] > 0 for row in rows)
    return ordinary, ordinary[:1] + ordinary[:0:-1]


def clocks(n):
    rows = lap(n)
    for j in range(1, n):
        ordinary, reflected = masks(rows, j)
        clock = 0
        for t, row in enumerate(rows):
            prefix = row[:j]
            following = inverse_sweep(prefix + (ordinary[t],))[:-1]
            assert following == rows[(t + 1) % len(rows)][:j]
            assert clock == t + n - sum(prefix)
            flux = sum(prefix) - sum(following)
            emission = b"" if ordinary[t] else bytes([0] + [1] * flux)
            assert len(emission) == 1 + flux
            assert emission == reflected[clock:clock + len(emission)]
            clock += len(emission)
        assert clock == len(rows)
    return (n - 1) * len(rows)


def physical():
    n, j, k, start = 24, 16, 32, 869
    rows = lap(n)
    site = Site(rows, j)
    core = slice(start + 3 * k // 8, start + 13 * k // 8)
    periods = tuple(period(w[core]) for w in (site.p, site.r))
    assert min(periods) > k // 8
    a, b = start + k // 4, start + 7 * k // 4
    shifts = range(k // 16 + 1)
    for s in range(-k // 16, k // 16 + 1):
        assert site.common[a:b] == site.common[a + s:b + s]
        assert all(site.direct(t, t + s) for t in range(a, b - 1)) == (s >= 0)
    interior = range(start + 3 * k // 4, start + 21 * k // 16 + 1)
    for sign, times in ((1, range(a, b)), (-1, interior)):
        for t in times:
            for side in (slice(None, j), slice(j + 1, None)):
                assert len({rows[t + sign * s][side] for s in shifts}) == len(shifts)
    print(f"width {n}, site {j}, core periods {periods}, legal shifts {list(shifts)}")


def square():
    n, j, k, start = 28, 16, 64, 7391
    rows = lap(n)
    site = Site(rows, j)
    core = slice(start + 3 * k // 8, start + 13 * k // 8)
    assert min(period(w[core]) for w in (site.p, site.r)) > k // 8
    a, b = start + k // 4, start + 7 * k // 4
    for s in (1, 2, 3):
        assert (site.common[a:b] == site.common[a + s:b + s]) == (s < 3)
        assert all(site.direct(t, t + s) for t in range(a, b - 1)) == (s < 3)
    vertices = range(4)
    for t in range(start + k // 2, start + 3 * k // 2):
        assert len({site.common[t + v] for v in vertices}) == 1
        for u, v in ((0, 1), (0, 2), (1, 3), (2, 3)):
            assert site.direct(t + u, t + v)
    times = range(start + 3 * k // 4, start + 5 * k // 4 + 1)
    distances = []
    for side in (slice(None, j), slice(j + 1, None)):
        distances.append(min(
            sum(x != y for x, y in zip(rows[t + u][side], rows[t + v][side]))
            for t in times for u, v in combinations(vertices, 2)
        ))
    assert distances == [4, 1]
    print(f"width {n}, site {j}, square minimum distances {distances}")


def reflection():
    n, j, k = 29, 25, 32
    assert k >= 8 * (n - j)
    rows = lap(n)
    ordinary, reflected = masks(rows, j)
    patterns = set()
    dates = []
    for x, d in ((3371, -1), (3857, 1)):
        assert abs(d) <= k // 32
        y = x + d
        z = len(rows) - y - 2 * k + 1
        dates.append((x, z))
        pair = ordinary[x:x + 2 * k], reflected[y:y + 2 * k]
        patterns.add(pair)
        assert ordinary[z:z + 2 * k] == pair[1][::-1]
        assert reflected[z + d:z + d + 2 * k] == pair[0][::-1]
    assert len(patterns) == 1
    periods = tuple(period(w[k // 2:3 * k // 2]) for w in patterns.pop())
    assert min(periods) > k // 8
    assert len({x + z for x, z in dates}) == len(dates)
    for starts in zip(*dates):
        for t in range(5 * k // 16 + 1):
            assert len({rows[s + t][:j] for s in starts}) == len(dates)
    print(f"width {n}, cut {j}, middle periods {periods}, date pairs {dates}")


if __name__ == "__main__":
    physical()
    square()
    reflection()
    print("verified prefix updates and emissions", sum(clocks(n) for n in range(2, 26)))
