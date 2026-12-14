"""Direct checks for rank-gap-return.md."""

from collections import Counter
from pathlib import Path
from runpy import run_path

here = Path(__file__).parent
records = run_path(str(here / "rank-visible-splice.py"))
strips = run_path(str(here / "rank-gap-strip.py"))


def observation(row, j):
    if any(row[j+1:j+2]):
        return 2
    return int(any(row[j+2:j+3]))


def check_packed(n):
    rows = records["lap"](n)
    totals = Counter()
    for j in range(1, n):
        def state(t):
            return observation(rows[t], j)

        previous = 0
        for e in records["visible"](rows, j):
            g, d, a, b, h, s = e
            before, after = state(g), state(d+1)
            assert all(state(t) == before for t in range(previous, g))
            previous = d+1
            if s == 1:
                assert (before == 2) == (a+b > 1)
                assert (after == 2) == (a+h > 1)
                continue
            drops = [t for t in range(g, d+1) if not any(rows[t][j+1:j+2])]
            assert len(drops) == s and drops[-1] == d
            gammas = [t-u-1 for t, u in zip(drops, [g-1]+drops[:-1])]
            q = rows[d][j]-1
            assert a == sum(1+v for v in gammas[:-1])+q
            r = [gammas[0]+h-1] + gammas[1:-1] + [b-1+q]
            assert gammas[-1] == r[-1] and all(x%2 == 1 for x in r)
            for i, t in enumerate(drops[:-1]):
                assert rows[t][j]-1 == r[i]
                assert all(rows[v][j+1] == r[i] for v in range(t+1, drops[i+1]))
            assert all((u == 1) == (v == 1) for u, v in zip(r, r[2:]))
            assert before == (2 if gammas[0] else int(r[1] > 1))
            assert after == (2 if q else int(r[-2] > 1))
            if a == 1:
                assert before == int(b > 2) and after == int(h > 2)
            if a == 3:
                assert after == (0, 2, 1)[before]
                if not after:
                    assert (h == 2) == (b == 2)
                totals[before, after] += 1
            assert (h == 2 and before == 0) == (b == 2 and after == 0)
            if h == b == 2 and before == 0:
                for t in range(a+1):
                    assert (tuple(rows[g+t][j:j+3]) + (0, 0))[:3] == ((2, 0, 0), (1, 1, 0))[t%2]
                totals["two empty"] += 1
            if h == b == 2 and before == after == 1:
                assert s%2 == 1 and s >= 3 and a >= 5
    return totals


def check_strips():
    for x, y in strips["LEGAL"]:
        data = strips["strip"](x, y)
        left, right = data[3], data[4]
        assert left.right == right.support()
        table = {}
        for g, end in strips["episodes"](left.right):
            if 5 <= g <= 49:
                a = next(t for t in range(g, end) if left.pile[t])-g
                table[g] = (a, left.pile[g-1]-1, end-g-a)
        expected = {g: (1, 2, 2) for g in range(5, 30, 6)}
        expected[35] = (5, 2, 2 if y else 4)
        if y:
            expected[49] = (5, 2, 4)
        assert table == expected, (x, y, table)
        assert right.right[29] == 0 and right.right[31] == 0


if __name__ == "__main__":
    check_strips()
    totals = sum((check_packed(n) for n in range(2, 21, 2)), Counter())
    assert all(totals[key] for key in [(0, 0), (1, 2), (2, 1), "two empty"])
    print(totals)
