"""Check adjacent-cut collision balances and rank-preserving paths."""

from itertools import accumulate

from rank_birth_positive import episodes
from rank_birth_tail import tail
from test_rank_block_mass import lap


def check(n):
    rows = lap(n)
    last = len(rows)
    right_targets = {}
    right_selected = {}
    right_unmarked = set()
    right_mass = []
    balance = []
    for i in range(n - 1, 0, -1):
        marked, _ = tail(rows, i)
        targets = {}
        negative = [0] * last
        selected = {}
        unmarked = set()
        for t, e, h, b in episodes(rows, i):
            a = e - t - b
            negative[t] = max(0, h - b)
            if a:
                selected[t + a + 1] = min(h, b)
                unmarked.update(range(t + a + 1, t + a + 1 + min(h, b)))
            if i == n - 1:
                assert h >= b
                continue
            d = b - h
            give = rows[e][i] - 1
            credit = right_selected.get(t + 1, 0)
            assert bool(credit) == bool(rows[t][i + 1])
            assert d + give == credit + balance[e] - balance[t + 1]
            if d <= 0:
                continue
            p = sum(rows[t][:i])
            v = t + 1
            for r in range(p + 1, p + d + 1):
                while right_mass[v + 1] < r:
                    v += 1
                assert v < e and right_mass[v] == r - 1
                u = e - d + r - p
                assert marked[u] and sum(rows[u][:i]) == r - 1 and v < u
                if v in right_unmarked:
                    targets[u] = (i + 1, v, r)
                else:
                    targets[u] = right_targets[v]
                    assert targets[u][2] == r
        assert len(set(targets.values())) == len(targets) == sum(marked)
        right_targets = targets
        right_selected = selected
        right_unmarked = unmarked
        right_mass = [sum(row[:i]) for row in rows]
        balance = list(accumulate((w - d for w, d in zip(marked, negative)), initial=0))


if __name__ == "__main__":
    for width in range(2, 31):
        check(width)
    print("Checked balances and rank paths through width 30.")
