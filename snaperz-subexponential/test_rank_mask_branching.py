"""Check the first-disagreement rule and its graph geometry."""

from itertools import product

from test_rank_birth_mixed import catalan_cycles
from test_rank_block_mass import lap
from test_rank_mask_interpolation import mask


def neighbors(i, n):
    return {j for j in (i-3, i-2, i-1, i+1) if 1 <= j < n}


def complete(n, window, hits):
    known = {j for j in window if any(abs(i-j) >= 3 for i in hits)} | hits
    for j in sorted(window - known):
        assert neighbors(j, n) <= known
        known.add(j)


def test_geometry():
    for n in range(8, 41):
        for h in range(1, n-1):
            window = set(range(max(1, h-12), min(n, h+11)))
            assert max(window) - min(window) <= 22
            for v in window:
                assert any(abs(v-i) >= 3 for i in window)
                hidden = {j for j in window if 0 < abs(j-v) <= 2}
                if not hidden & {h, h+1}:
                    continue
                for i in window:
                    if abs(i-v) >= 5:
                        assert all(abs(i-j) >= 3 for j in hidden)
                        continue
                    assert neighbors(i, n) <= window
                    for j in neighbors(i, n):
                        if j != i-3:
                            complete(n, window, {i, j})
                            continue
                        assert neighbors(j, n) <= window
                        for z in neighbors(j, n):
                            complete(n, window, {i, j, z})


def test_reverse_prefixes():
    for n in range(2, 10):
        for rows in catalan_cycles(n):
            for i, size in product(range(1, n), (1, 2, 4, 8)):
                observed = {}
                for t, x in enumerate(rows):
                    # The partial-wait flag at tick zero is fixed by the supports.
                    left = max(0, i-2)
                    initial = tuple(bool(a) for a in x[left:i+1]) + (bool(rows[(t+1) % len(rows)][i]),)
                    history = tuple(mask(rows[(t-d) % len(rows)], j)
                                    for j in sorted(neighbors(i, n)) for d in range(size+3))
                    out = tuple(mask(rows[(t-d) % len(rows)], i) for d in range(size+1))
                    assert observed.setdefault((initial, history), out) == out


def test_two_rounds():
    # Check all branches of short reverse-prefix tries on actual packed laps.
    hits = set()
    for n in (16, 17, 21):
        rows = lap(n)
        words = [sum(mask(x, j) << j for j in range(1, n)) for x in rows]
        for i in range(1, n):
            group = {}
            field = sum(1 << j for j in neighbors(i, n))
            for t, x in enumerate(rows):
                key = (tuple(bool(a) for a in x[max(0, i-2):i+1]),
                       bool(rows[(t+1) % len(rows)][i]),
                       tuple(words[t-d] & field for d in range(7)))
                value = tuple(words[t-d] >> i & 1 for d in range(5))
                if key in group:
                    hits.add(n)
                assert group.setdefault(key, value) == value
    assert len(hits) == 3
