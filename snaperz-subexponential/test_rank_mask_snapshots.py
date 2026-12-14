"""Exact snapshot and local-period checks for the binary strip tests."""

from itertools import product
from random import Random

from rank_mask_snapshots import masks, observation
from test_rank_block_mass import lap


def check(rows, t, edge, d, bound, z):
    p, n = len(rows), len(rows[0])
    first, reverse = rows[t % p], rows[(1 - t - d) % p]
    readings = {
        a: observation(first, reverse, min(a, z), max(a, z), d, bound)
        for a in range(max(0, edge - bound), min(n, edge + bound) + 1)
        if a != z
    }
    # The trivial difference at the reference has only the gap field.
    readings[z] = d

    def collision(v):
        row = rows[v % p]
        return int(row[edge - 1] > 0 and row[edge] > 0)

    expected = [(collision(v), collision(-v)) for v in range(t, t + d)]
    assert masks(n, edge, bound, readings) == expected


def test_clipped_intervals():
    for n in range(2, 13):
        rows = lap(n)
        for t in range(len(rows)):
            for edge in range(1, n):
                for d in range(1, 6):
                    check(rows, t, edge, d, 5, (t + edge) % (n + 1))


def test_long_gaps_and_seam():
    rng = Random(53)
    for n in (16, 17, 18, 19, 21):
        rows = lap(n)
        for _ in range(100):
            d = rng.randint(1, 60)
            check(
                rows,
                rng.randrange(len(rows)),
                rng.randint(1, n - 1),
                d,
                d,
                rng.randrange(n + 1),
            )
        check(rows, len(rows) - 7, n // 2, 467, 932, 0)


def test_clipping_is_needed_up_to_d():
    for d in range(2, 101):
        # Use the packed root for even d and its first inverse successor
        # for odd d. The moving pile has a left neighbor on its last tick.
        n = d + d % 2
        first = (1,) * (d % 2) + (d,) + (0,) * (d - 1)
        clipped = tuple(min(v, d - 1) for v in first)

        def last_bit(row, n=n, d=d):
            data = {0: d}
            for a in range(1, n + 1):
                data[a] = observation(row, row, 0, a, d, d)
            return masks(n, n - 1, d, data)[-1][0]

        assert last_bit(first) == 1
        assert last_bit(clipped) == 0


def test_small_star_bound():
    # Exhaust every two-bit cyclic word through length six. For each fixed
    # center check the stronger local inequalities before taking the maximum.
    for n in range(1, 7):
        for word in product(range(4), repeat=n):
            doubled = word * 4

            def count(k, doubled=doubled, n=n):
                return len({doubled[t : t + k] for t in range(n)})

            for k in range(1, n // 3 + 1):
                fibers = {}
                for t in range(n):
                    pair = doubled[t : t + 3 * k]
                    x = tuple(v // 2 for v in pair)
                    y = tuple(v % 2 for v in pair)
                    p = next(a for a in range(1, 3 * k + 1) if x[:-a] == x[a:])
                    if any(y[:-a] == y[a:] for a in range(1, p + 1)):
                        fibers.setdefault((x, p), set()).add(y)
                for (_, p), words in fibers.items():
                    if p <= k:
                        assert len(words) * p <= count(2 * p)
                    else:
                        assert len(words) * k <= count(4 * k)
