"""Cross-check the mask-only diagonal, transport and interval arguments."""

from collections import defaultdict
from itertools import product

from rank_mask_diagonals import minimum, paired_word, path_values, preceding
from rank_mask_passages import current
from rank_strip_entropy import collisions
from test_rank_block_mass import lap


def test_transfers():
    for n in range(2, 20):
        rows = lap(n)
        masks = list(map(collisions, rows))
        for edge in range(1, n):
            zeros = [t for t, m in enumerate(masks) if not m >> edge & 1]
            for q, t in enumerate(zeros):
                u = (-t-n+sum(rows[t][:edge])) % len(rows)
                assert u == zeros[-q]
                assert current(rows[t], edge) == preceding(masks, edge, u)
                for radius in range(n):
                    amounts = path_values(rows, edge, t, radius)
                    residual = minimum(masks, edge, u, radius)
                    if amounts is None:
                        assert residual == 0
                        break
                    actual = tuple(preceding(masks, edge+j, u-j)
                                   for j in range(-radius, radius+1))
                    assert amounts == actual
                    assert min(amounts) == residual


def test_mask_word():
    for n in (6, 9, 12, 17, 21):
        rows = lap(n)
        masks = list(map(collisions, rows))
        for edge in (1, n//2, n-1):
            zeros = [t for t, m in enumerate(masks) if not m >> edge & 1]
            for b in (0, 1, 2, n//2):
                pairs = paired_word(rows, edge, b)
                for q, t in enumerate(zeros):
                    amounts = path_values(rows, edge, t, b)
                    assert pairs[q][1] == (min(amounts) if amounts else 0)
                    assert pairs[q][0] == pairs[-q][1]


def test_common_support_subtracts_the_minimum():
    # The proof groups copies by the *whole* local history. Recovering a
    # full path before and after the crossing needs only a shorter segment.
    nontrivial = 0
    for n in range(5, 20):
        rows = lap(n)
        masks = list(map(collisions, rows))
        supports = [sum((x > 0) << j for j, x in enumerate(row)) for row in rows]
        for edge in range(2, n-1):
            for b in (1, 2):
                if edge <= b or edge+b >= n:
                    continue
                groups = defaultdict(set)
                take = ((1 << (2*b+2))-1) << (edge-b-1)
                for t in range(len(rows)):
                    if masks[t] >> edge & 1:
                        continue
                    u = (-t-n+sum(rows[t][:edge])) % len(rows)
                    value = current(rows[t], edge)
                    residual = minimum(masks, edge, u, b)
                    key = tuple(supports[v % len(rows)] & take
                                for v in range(t-2*n, t+2*n+1))
                    groups[key].add((value, residual))
                for values in groups.values():
                    assert len({v-a for v, a in values}) == 1
                    nontrivial += len(values) > 1
    assert nontrivial == 0  # these small examples have no long ambiguity


def test_minimum_without_hidden_discharge():
    for pattern in product(range(8), repeat=4):
        masks = [0, *pattern]
        for t in range(len(masks)):
            assert minimum(masks, 1, t, 1) == 0
            assert minimum(masks, 2, t, 1) == 0


def test_hidden_packed_amount():
    from snaperz import sweep
    from test_rank_charge_seventeen import inverse

    # These are genuine ambiguities, unlike the short laps above. Use
    # negative-time rows directly to avoid building the rest of the lap.
    n, edge = 49, 36
    centers = (26022, 264741)
    x = y = (n,) + (0,)*(n-1)
    samples = []
    masks = []
    windows = [[], []]
    for t in range(centers[-1]+2*n+1):
        for i, center in enumerate(centers):
            if abs(t-center) <= 2*n:
                windows[i].append(x)
        if t in centers:
            samples.append((t+n-sum(x[:edge]), current(x, edge)))
        masks.append(collisions(y))
        x = inverse(x)
        y = sweep(y)
    assert samples == [(26031, 2), (264751, 1)]
    for x, y in zip(*windows):
        assert tuple(map(bool, x[34:38])) == tuple(map(bool, y[34:38]))
    masks.reverse()
    for window, (s, f) in zip(windows, samples):
        values = path_values(window, edge, 2*n, 1)
        assert values and minimum(masks, edge, len(masks)-1-s, 1) == min(values) == f
