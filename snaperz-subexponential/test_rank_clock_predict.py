"""Cross-check seven-cut predictions using independently recovered run data."""

from collections import Counter
from itertools import islice, pairwise
from pathlib import Path
from runpy import run_path

from rank_clock_predict import predict, source
from snaperz import states

quiet = run_path(str(Path(__file__).with_name("rank-clock-quiet.py")))
cycle = quiet["cycle"]
adjusted = quiet["adjusted"]


def check(rows, counts, restart=False):
    n, p = len(rows[0]), len(rows)
    masses = [None] + [adjusted(rows, i) for i in range(1, n)]
    for r in range(7, n):
        strip = masses[r - 6 : r + 1]
        resets = [t for t in range(p) if any(w[t - 1] != w[t] for w in strip)]
        if not resets:
            resets = [0]
        for a, b in pairwise(resets + [resets[0] + p]):
            for start in range(a, b if restart else a + 1):
                t = start % p
                c = [v[t] - u[t] for u, v in pairwise(strip)]
                y = [masses[i][t] - sum(rows[t][:i]) for i in range(r - 6, r + 1)]
                steps = b - start if len(resets) > 1 else 2 * p
                for pos, value in enumerate(islice(predict(c, y), steps), start):
                    j = pos % p
                    assert value == masses[r][j] - sum(rows[j][:r]), (n, t, j, c, y)
                counts[source(c)[0]] += steps


def test_catalan_cycles():
    counts = Counter()
    for n in range(8, 11):
        seen = set()
        for x in states(n):
            if x not in seen:
                rows = cycle(x)
                seen.update(rows)
                check(rows, counts, restart=True)
    assert counts["silent"] and counts["isolated"]


def test_packed():
    counts = Counter()
    for n in (12, 16, 21, 22, 27, 28):
        check(cycle((n,) + (0,) * (n - 1)), counts)
    assert counts["negative"] and counts["alternating"]
