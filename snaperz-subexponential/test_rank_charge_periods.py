"""Check the reduced right-hand phase for independently repeating strips."""

from collections import Counter
from itertools import pairwise
from math import lcm
from random import Random

from test_rank_clock_predict import adjusted, cycle


def period(word):
    return next(
        (p for p in range(1, len(word) // 4 + 1) if word[p:] == word[:-p]), None
    )


def check(rows, mass, out):
    n = len(rows[0])
    total = len(rows)
    cuts = [(0, 1, 1)]
    for i in range(1, n):
        p = period(bytes(sum(row[:i]) * 2 + bool(row[i]) for row in rows))
        a = period(mass[i])
        if p and a:
            cuts.append((i, p, a))
            out["inner"] += 1
    cuts.append((n, 1, 1))
    found = False
    for (l, p, _), (r, b, a) in pairwise(cuts):
        phase = lcm(p, a)
        out["keys"] += 1
        out["saving"] += phase < lcm(p, b)
        seen = {}
        for t, x in enumerate(rows[: total // 2]):
            key = (t % phase, x[l:r])
            if key in seen:
                e = t - seen[key]
                out["repeats"] += 1
                assert all(
                    x[l:r] == y[l:r] for x, y in zip(rows[:-e], rows[e:], strict=True)
                )
                assert not e % b
                break
            seen[key] = t
        else:
            found = True
    assert found


def test_reduced_phase():
    stats = Counter()
    rng = Random(107)
    for n in (16, 18, 21, 22, 27, 28):
        rows = cycle((n,) + (0,) * (n - 1))
        p = len(rows)
        masses = [b""] + [adjusted(rows, i) * 2 for i in range(1, n)]
        for _ in range(30):
            t = rng.randrange(p)
            k = rng.randrange(12, min(4 * n, p) + 1)
            check((rows + rows)[t : t + k], [w[t : t + k] for w in masses], stats)
    assert stats["repeats"] and stats["saving"]
