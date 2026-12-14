"""Verify the two prefix currents and the simultaneous strip label bound."""

from itertools import accumulate

from arithmetic_return_family import inverse_sweep
from rank_birth_positive import episodes
from test_rank_block_mass import lap


def check(rows, sites):
    n = len(rows[0])
    prefixes = [list(accumulate(row, initial=0)) for row in rows]
    deepest = 0
    for i in sites:
        runs = episodes(rows, i)
        for start in range(len(runs)):
            holes = []
            costs = [0]
            dual = [0]
            for t, e, h, b in runs[start : start + 16]:
                m = e - t
                star = h + m - b
                if m < 2 or star < 2 or (holes and t != holes[-1]):
                    break
                if not holes:
                    holes.append(t)
                holes.append(e + 1)
                costs.append(costs[-1] + m - 1)
                dual.append(dual[-1] + star - 1)
            if not holes:
                continue
            length = len(holes) - 1
            for d in range(1, min(length + 1, n - i)):
                for j in range(d - 1, length):
                    if not all(
                        rows[v][i + d]
                        for v in range(holes[j] + 2 - d, holes[j + 1] - d)
                    ):
                        length = j
                        break
                if length < d:
                    break
                deepest = max(d, deepest)
                for j in range(length - d + 1):
                    mass = prefixes[holes[j + d] - d][i + d]
                    assert mass == prefixes[holes[j]][i] + costs[j + d] - costs[j]
                    assert mass == prefixes[holes[j + d]][i] + dual[j + d] - dual[j]
                if d == 1:
                    continue
                g = 2 if n % 2 == 0 else 1
                for u in range(holes[d] - d, holes[length] - d + 1):
                    row = rows[u]
                    for s in range(1, d):
                        x = row[i + s]
                        assert (x == 0) == (u + s in holes)
                        if x:
                            assert x + (row[i + s - 1] == 0) >= g + 1
                    assert sum(row[i + 1 : i + d]) >= g * (d - 1) - g - 2
    return deepest


def long_band(g):
    """Use a padded Catalan patch of the rigid sector through sixteen gaps."""
    cells = (0, g) + (g + 1,) * g
    head = (g + 1,) * 2
    word = head + cells * 41
    n = sum(word)
    assert n % 2 == g % 2
    assert min(a - j for j, a in enumerate(accumulate(word), 1)) >= 0
    rows = [word + (0,) * (n - len(word))]
    for _ in range(16 * len(cells)):
        rows.append(inverse_sweep(rows[-1]))
    i = len(head) + 20 * len(cells)
    assert check(rows, [i]) == 16


if __name__ == "__main__":
    for grid in (1, 2):
        long_band(grid)
    maximum = max(check(lap(n), range(1, n - 1)) for n in range(3, 31))
    print(f"Checked packed widths through 30. Maximum tested depth {maximum}.")
