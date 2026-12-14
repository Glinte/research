"""First disagreements and recovery from differently encoded charge pairs."""

from itertools import combinations
from random import Random

from arithmetic_return_family import inverse_sweep
from test_rank_clock_predict import adjusted, cycle


def trees(vertices):
    """All possible sets of changed letters with one fixed per head pair."""
    pairs = [vertices[:2], vertices[2:4]]
    for mask in range(1, 1 << len(vertices)):
        changed = {i for j, i in enumerate(vertices) if mask >> j & 1}
        if any(changed.issuperset(pair) for pair in pairs):
            continue
        edges = [
            (i, j)
            for i, j in combinations(vertices, 2)
            if (i in changed) != (j in changed) and (i, j) not in pairs
        ]
        reached = {vertices[4]}
        tree = []
        while True:
            new = next(
                ((i, j) for i, j in edges if (i in reached) != (j in reached)), None
            )
            if new is None:
                break
            reached.update(new)
            tree.append(new)
        missing = set(vertices) - reached
        assert len(missing) <= 1
        if missing:
            assert len(changed) == 1 and tuple(sorted(changed | missing)) in pairs
        seed = next(a for a, b in pairs if {a, b} <= reached)
        yield tree, seed, missing


def test_cut_graphs():
    assert len(list(trees(tuple(range(1, 8))))) == 71


def decode(rows, masses, start, length, terminal, tree, seed, missing):
    """Give each edge its own relabeling, with no common encoding at vertices."""
    n = len(rows[0])
    period = len(rows)
    size = 2 * n + 1
    random = Random(71)
    codes = {}
    for edge in tree:
        for i in edge:
            code = list(range(size))
            random.shuffle(code)
            codes[edge, i] = code

    def charge(i, t):
        return masses[i][(t + 1) % period] - masses[i][t]

    prefix = rows[start][:terminal]
    v = prefix + (masses[terminal][start] - sum(prefix),)
    fluxes = []
    observed = []
    for step in range(length):
        t = (start + step) % period
        known = {seed if v[seed] else seed + 1: 0}
        for _ in range(len(tree)):
            for edge in tree:
                i, j = edge
                if (i in known) == (j in known):
                    continue
                if j in known:
                    i, j = j, i
                a, b = codes[edge, i], codes[edge, j]
                letter = (a[charge(i, t) + n] + b[charge(j, t) + n]) % size
                known[j] = b.index((letter - a[known[i] + n]) % size) - n
        assert known[terminal] == charge(terminal, t)
        assert all(charge(i, t) == u for i, u in known.items())
        if missing:
            (s,) = missing
            observed.append(charge(s, t))
            fluxes.append(v[s - 1] * (not v[s]) - bool(v[s - 1]))
        v = list(inverse_sweep(v))
        v[-1] += known[terminal]
        assert tuple(v[:-1]) == rows[(t + 1) % period][:terminal]

    if missing:
        # The last birth may have a clipped run. Supply its remaining count.
        end = (start + length) % period
        y = masses[s][end] - sum(rows[end][:s])
        for f, u in zip(reversed(fluxes), reversed(observed), strict=True):
            assert u == (y - f if f > 0 else 0)
            y = 0 if f > 0 else y - f


def test_recovery():
    rng = Random(781)
    for n in (16, 21, 22):
        rows = cycle((n,) + (0,) * (n - 1))
        masses = [None] + [adjusted(rows, i) for i in range(1, n)]
        vertices = (2, 3, 5, 6, 9, n - 4, n - 1)
        for tree, seed, missing in trees(vertices):
            start = rng.randrange(len(rows))
            decode(rows, masses, start, 2 * n, 9, tree, seed, missing)


def test_separated_positions():
    for m in (16, 25):
        n = 32 * m
        for h in range(n):
            first = []
            for a in (0, 3):
                left = h - (a + 1) * m if h >= 4 * m + 7 else 0
                right = h + 1 + a * m if h + 4 * m < n else n
                assert left <= h < right and right - left <= 8 * m + 7
                sites = list(range(left - 6, left + 1)) if left else []
                if right < n:
                    sites.append(right)
                assert sites and min(sites) > 0 and max(sites) + m - 1 < n
                first.append(sites)
            assert all(abs(i - j) >= 2 * m - 1 for i in first[0] for j in first[1])
        for start in (1, 8 * m + 1, 16 * m + 1):
            # Each prescribed target excludes at most 2m starts from each bin.
            for target in range(1, n):
                forbidden = sum(
                    min(abs(i - target), abs(i + 1 - target)) < m
                    for i in range(start, start + 6 * m)
                )
                assert forbidden <= 2 * m
