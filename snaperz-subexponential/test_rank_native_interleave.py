"""Cross-check transport and clipped clocks from rank-native-interleave.md."""

from itertools import accumulate, groupby
from random import Random
from unittest import TestCase

from test_rank_block_mass import lap


def trajectories(n):
    rows = lap(n)
    mass = [list(accumulate(row, initial=0)) for row in rows]
    flux = [[x-y for x, y in zip(v, u, strict=True)]
            for v, u in zip(mass, mass[1:]+mass[:1], strict=True)]
    return rows, mass, flux


def check_clipping(n, mass, flux, a, b, j, cap):
    p = len(mass)

    def z(t):
        return t + n - mass[t % p][j]

    if z(a) == z(b):
        assert all(flux[t % p][j] == -1 for t in range(a, b))
        return 0
    left = next(t for t in range(a, b) if flux[t % p][j] != -1) - a
    right = b-1-next(t for t in reversed(range(a, b)) if flux[t % p][j] != -1)
    w, q = 1-z(b), -z(a)
    assert 1-b-n <= w <= q <= -a
    assert mass[b % p][j] - mass[a % p][j] == (
        left + right + sum(flux[t % p][j] for t in range(w, q)))
    # Internal large releases correspond one for one to the internal long runs.
    inner = (flux[t % p][j] for t in range(a+left, b-right))
    lengths = [len(list(g)) for f, g in groupby(inner) if f == -1]
    actual = [flux[t % p][j] for t in range(w, q) if flux[t % p][j] >= cap]
    assert actual == [v for v in reversed(lengths) if v >= cap]
    return len(actual)


def check_transport(rows, mass, flux, a, b, j, l, cap):
    p = len(rows)
    exits = set()
    live = {}
    count = weight = 0
    for t in range(a, b):
        row = rows[t % p]
        after = {}
        for site, amount in live.items():
            assert row[site] >= amount
            dest = site + (row[site+1] == 0)
            remaining = amount - (dest-site)
            if dest == l:
                assert t not in exits and flux[t % p][l] >= remaining
                exits.add(t)
            else:
                assert dest not in after
                after[dest] = remaining
        transfer = flux[t % p][j]
        if transfer >= cap:
            count += 1
            weight += transfer-cap+1
            if transfer > l-j:
                assert j not in after
                after[j] = transfer
        live = after
    end = mass[b % p][l]-mass[b % p][j]
    assert sum(live.values()) <= end
    assert weight-(l-j)*count <= end+sum(flux[t % p][l] for t in exits)
    return len(exits), len(live)


class InterleaveTests(TestCase):
    def test_clipping(self):
        hits = 0
        for n in range(2, 14):
            rows, mass, flux = trajectories(n)
            for a in range(len(rows)):
                for j in range(1, n):
                    for length in (1, 3, n, 2*n):
                        hits += check_clipping(n, mass, flux, a, a+length, j, 3-n%2)
        self.assertGreater(hits, 0)

    def test_transport(self):
        rng = Random(231)
        counts = [0, 0]
        for n in (6, 9, 12, 14, 17, 18, 19, 21, 24):
            rows, mass, flux = trajectories(n)
            for _ in range(500):
                a = rng.randrange(len(rows))
                b = a+rng.randint(1, 2*n)
                j, l = sorted(rng.sample(range(1, n), 2))
                found = check_transport(rows, mass, flux, a, b, j, l, rng.choice((2, 3)))
                for i in range(2):
                    counts[i] += found[i]
        self.assertGreater(min(counts), 0)
