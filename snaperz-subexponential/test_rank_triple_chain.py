"""Check the chain of signed readings in both time parities."""

from itertools import accumulate, pairwise, product
from random import Random

from rank_triple_stream import crossing
from test_rank_block_mass import lap


def read(rows):
    n = len(rows[0])
    data = []
    for t, row in enumerate(rows):
        prefix = list(accumulate(row, initial=0))
        values = [p + bool(x) for p, x in zip(prefix[:-1], row, strict=True)]
        g = [y - x for x, y in pairwise(values)]
        v = [0] + [crossing(row, i) for i in range(1, n)]
        for i in range(1, n - 1):
            if (t + i) % 2:
                assert v[i + 1] >= 0
            elif v[i + 1] <= 0:
                z = g[i] - v[i]
                assert v[i] >= 0
                assert v[i + 1] == -max(0, z - 1)
                assert g[i] + v[i + 1] - v[i] == min(1, z)
        data.append((g, v))
    return data


def test_local_and_opposite():
    counts = [0, 0]
    for n in range(4, 25, 2):
        rows = lap(n)
        assert len(rows) % 2 == 0
        data = read(rows)
        for i in range(1, n - 1):
            rules = [set(), set()]
            for t, (g, v) in enumerate(data):
                rules[t % 2].add((g[i], v[i], v[i + 1]))
            for a, b in ((0, 0), (1, 1), (0, 1)):
                for (g, v, w), (h, x, y) in product(rules[a], rules[b]):
                    if (w == 1) != (y == 1):
                        continue
                    if a == b:
                        assert abs(g + w - v - (h + y - x)) + abs(w - y) <= abs(
                            g - h
                        ) + abs(v - x)
                        counts[0] += w != y
                    elif (v == 1) == (x == 1):
                        assert not (v == 1 and w == 0)
                        assert v >= 0 or x >= 0
                        assert w >= 0 or y >= 0
                        counts[1] += w != y
    assert min(counts) > 0


def test_packed_intervals():
    random = Random(295)
    changed = [0, 0]
    for n in (12, 16, 20, 22, 24, 28):
        rows = lap(n)
        p = len(rows)
        data = read(rows)
        for _ in range(2500):
            a, b = sorted(random.sample(range(1, n), 2))
            t = random.randrange(p)
            s = (t + random.choice([0, 1, random.randrange(p)])) % p
            opposite = (s - t) % 2
            initial = sum(abs(data[t][0][i] - data[s][0][i]) for i in range(a, b))
            incoming = outgoing = 0
            for k in range(2 * n):
                v = data[(t + k) % p][1]
                x = data[(s + k) % p][1]
                if any(
                    (v[i] > 0) != (x[i] > 0) for i in range(a + 1 - opposite, b + 1)
                ):
                    break
                incoming += abs(v[a] - x[a])
                outgoing += abs(v[b] - x[b])
                changed[opposite] += v[b] != x[b]
                if opposite:
                    assert outgoing <= incoming + sum(
                        data[t][0][i] + data[s][0][i] for i in range(a, b)
                    )
                else:
                    g, h = data[(t + k + 1) % p][0], data[(s + k + 1) % p][0]
                    assert (
                        outgoing + sum(abs(g[i] - h[i]) for i in range(a, b))
                        <= incoming + initial
                    )
    assert min(changed) > 0
