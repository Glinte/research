"""Backward support interpolation at a missing collision edge."""

from random import Random

from test_rank_birth_mixed import catalan_cycles
from test_rank_block_mass import lap


def interpolate(left, next_left, hit, right, after, second):
    if not left:
        return after
    if after:
        return right
    if hit:
        return next_left
    return second


def mask(x, i):
    return int(0 < i < len(x) and bool(x[i - 1] and x[i]))


def test_local():
    for n in range(2, 10):
        for rows in catalan_cycles(n):
            for t, x in enumerate(rows):
                y = rows[(t + 1) % len(rows)]
                z = rows[(t + 2) % len(rows)]
                for l in range(n - 1):
                    assert interpolate(
                        bool(x[l]),
                        bool(y[l]),
                        mask(x, l),
                        mask(x, l + 2),
                        bool(y[l + 1]),
                        bool(z[l + 1]),
                    ) == bool(x[l + 1])


def fill(l, start, end, window, seen):
    # Support scan, with one terminal bit for an unfinished wait.
    x = window[end]
    waiting = bool(x[l] and not x[l - 1]) if l >= 2 else False
    support = {}
    for j in range(end, start - 1, -1):
        if l < 2:
            support[j] = not l or seen[l, j]
        elif seen[l, j]:
            support[j] = True
            waiting = (
                not seen[l, j - 1]
                and not seen[l, j - 2]
                and not (seen[l - 2, j - 2] and not seen[l - 2, j - 1])
            )
        else:
            waiting = waiting and not seen[l - 1, j]
            support[j] = waiting
    first, second = (
        bool(window[end][l + 1]),
        bool(window[end + 1][l + 1]),
    )
    for j in range(end - 1, start - 1, -1):
        first, second = (
            interpolate(
                support[j],
                support[j + 1],
                seen[l, j],
                seen[l + 2, j],
                first,
                second,
            ),
            first,
        )
        seen[l + 1, j] = int(support[j] and first)


def test_reconstruction():
    random = Random(158)
    for n in (*range(6, 18), 21, 22, 27, 28):
        rows = lap(n)
        k = n + 4
        for h in range(1, n - 1):
            t = random.randrange(len(rows))
            window = [rows[(t + j) % len(rows)] for j in range(-4, k + 5)]
            vertices = range(max(1, h - 5), min(n, h + 4))
            for center in vertices:
                visible = {i for i in vertices if abs(i - center) in (0, 2, 3, 4, 5, 6)}
                seen = {
                    (i, j): mask(window[j], i)
                    for i in visible | {0, n}
                    for j in range(k + 8)
                }

                if h - 1 <= center <= h + 2:
                    if center >= 2:
                        fill(center - 2, 2, k + 5, window, seen)
                    if center <= h:
                        fill(center, 4, k + 4, window, seen)
                for j in range(4, k + 4):
                    assert (seen[h, j], seen[h + 1, j]) == (
                        mask(window[j], h),
                        mask(window[j], h + 1),
                    )
