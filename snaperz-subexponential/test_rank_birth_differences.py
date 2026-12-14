"""Recover mixed strip inputs from hidden-reference differences."""

from collections import Counter
from itertools import accumulate

from rank_birth_positive import episodes, recover
from test_rank_birth_mixed import terminal
from test_rank_block_mass import lap
from test_rank_charge_differences import sites


def test_reference_and_clock_margins():
    for n in (16, 21, 22):
        rows = lap(n)
        p = len(rows)
        prefix = [tuple(accumulate(row, initial=0)) for row in rows]
        masses = {}
        births = {}
        for i in range(1, n):
            masses[i] = terminal(rows, prefix, i, Counter(), packed=True)
            word = [0] * p
            for t, _, h, b in episodes(rows, i):
                word[t] = max(0, b - h)
            births[i] = word

        for left, right in ((0, 7), (7, 11), (11, n)):
            chosen = sites(n, left, right)
            for z in set(births) - set(chosen):
                start = (p - 3 * z) % p
                direct = {i: [] for i in chosen}
                reflected = {i: [] for i in chosen}
                for t in range(start, start + 4 * n):
                    x = {i: births[i][t % p] - births[z][t % p] for i in chosen}
                    y = {i: births[i][(-1 - t) % p] - births[z][t % p] for i in chosen}
                    key = -min(x[chosen[0]], x[chosen[1]])
                    assert key == births[z][t % p]
                    for i in chosen:
                        direct[i].append(x[i] + key)
                        reflected[i].append(y[i] + key)
                for i in chosen:
                    r = masses[i]
                    record = max(t + n - r[(t + start) % p] for t in range(-n - 1, 0))
                    got = recover(
                        n,
                        direct[i][: 3 * n],
                        reflected[i],
                        r[start],
                        record,
                        mixed=True,
                    )
                    assert got == [r[(t + start) % p] for t in range(3 * n + 1)]
