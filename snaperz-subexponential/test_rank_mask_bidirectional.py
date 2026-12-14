"""Reconstruct every neighborhood of the ordinary mask-pair proof."""

from itertools import combinations, pairwise

from snaperz import sweep
from test_rank_block_mass import lap


def scan_support(left, ticks, mask, fill):
    support = {}
    for t in reversed(ticks):
        if mask(left, t):
            support[t] = True
            if not mask(left, t - 1):
                drop = mask(left - 2, t - 2) and not mask(left - 2, t - 1)
                fill = not (drop or mask(left, t - 2))
        else:
            if mask(left - 1, t):
                fill = False
            support[t] = fill
    return support


def replay(n, left, right, center, ticks, mask, reflected, mass, seed, fill):
    """Ticks are the transitions, excluding the final reconstructed row."""
    masses = {ticks.start: mass}
    flux = {}
    for t in ticks:
        if mask(center, t):
            f = -1
        else:
            b = t + n - masses[t]
            assert not reflected(b)
            f = 0
            while reflected(b + f + 1):
                f += 1
        flux[t] = f
        masses[t + 1] = masses[t] - f

    if center == right:
        support = scan_support(left, ticks, mask, fill)
        strip = {ticks.stop: seed}
        for t in reversed(ticks):
            row = list(strip[t + 1])
            row[0] = row[0] + mask(left, t) if support[t] else 0
            previous = list(sweep(row))
            previous[-1] += flux[t]
            strip[t] = tuple(previous)
        return {t: (masses[t] - sum(x), x) for t, x in strip.items()}

    strip = {ticks.start: seed}
    for t in ticks:
        row = strip[t]
        flows = [flux[t]]
        for a, b in pairwise(row):
            flows.append(a * (b == 0) - (a > 0))
        flows.append(row[-1] * (1 - mask(right, t)) - (row[-1] > 0))
        strip[t + 1] = tuple(a + flows[i] - flows[i + 1] for i, a in enumerate(row))
    return {
        t: (masses[t] + sum(row[: left - center]), row[left - center :])
        for t, row in strip.items()
    }


def check(rows, left, right, center, sign, start, k):
    n, p = len(rows[0]), len(rows)
    if sign == 1:
        ticks = range(start, start + k - 1)
    else:
        ticks = range(-start - k + 1 - n, -start)
    d = 2 * n + 4
    neighbors = range(left - 2, left + 1) if center == right else (right,)

    def bit(i, direction, t):
        assert start - d <= t < start + k + d
        assert i == center or (direction == sign and i in neighbors)
        row = rows[direction * t % p]
        return int(row[i - 1] > 0 and row[i] > 0)

    def mask(i, t):
        return bit(i, sign, sign * t)

    def reflected(q):
        return bit(center, -sign, sign * q)

    first = rows[ticks.start % p]
    mass = sum(first[:center])
    fill = None
    if center == right:
        seed = rows[ticks.stop % p][left:right]
        fill = rows[(ticks.stop - 1) % p][left] > 0
    else:
        seed = first[center:right]
    result = replay(n, left, right, center, ticks, mask, reflected, mass, seed, fill)
    for t, (base, piles) in result.items():
        row = rows[t % p]
        assert (base, piles) == (sum(row[:left]), row[left:right])
    if sign < 0:
        for t in range(start, start + k):
            for i in range(left, right + 1):
                count = 0
                for b in range(1, n + 1):
                    base, piles = result[-t - n + b]
                    count += base + sum(piles[: i - left]) >= b
                assert count == sum(rows[t % p][:i])


def test_every_neighborhood():
    for n in range(5, 14):
        rows = lap(n)
        for left, right in combinations(range(3, n), 2):
            for center in (left - 2, left - 1, left, right):
                for sign in (-1, 1):
                    check(rows, left, right, center, sign, -2, len(rows) + 2)


def test_restart():
    # Include the two long gaps requiring the leftmost mask at width 29.
    rows = lap(29)
    for start in [1830, 2752, 0, len(rows) - 4]:
        for sign in (-1, 1):
            check(rows, 24, 28, 28, sign, start, 24)
