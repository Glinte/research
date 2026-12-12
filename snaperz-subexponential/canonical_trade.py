"""A Boolean occupation trade entirely within the packed width-28 orbit."""

from collections import Counter
from itertools import accumulate, combinations

from controlled_peak import positions
from facilitated_sweep import dyck
from snaperz import sweep

# Index bits in order left, middle, right. Times counted from all ones.
TIMES = (5500, 4094, 6170, 3826, 1956, 3362, 1186, 3530)
CUTS = (1186, 1956, 3362, 3530, 3826, 4094, 5500, 6170)
ARCS = tuple(zip(CUTS[::2], CUTS[1::2]))
BLOCKS = (
    ("1113", "3111"),
    ("020013130000330", "020033110000330"),
    ("600000000", "231000000"),
)


def cycle():
    row = (1,)*28
    data = [row]
    while (row := sweep(row)) != data[0]:
        data.append(row)
    return data


def vertex(k):
    return tuple(map(int, "".join(block[(k >> i) & 1]
                                  for i, block in zip((2, 1, 0), BLOCKS))))


def removed():
    return {t for a, b in ARCS for t in range(a, b)}


def sections(x, left=8, middle=16):
    return x[:left], x[left:middle], x[middle:]


def snapshot(row):
    """Three zones in several coordinate systems at once."""
    aug = tuple(zip(row, accumulate(row)))
    bits = dyck(row)
    p = positions(row)
    return tuple(zip(sections(aug), sections(bits, 17, 36), sections(p, 9, 20)))


def histories(data):
    """Ten complete time slices at all eight corners, grouped by zone."""
    return [tuple(zip(*(snapshot(data[t+d]) for d in range(-6, 4)))) for t in TIMES]


def pair_histograms(windows):
    return tuple(Counter((z[i], z[j]) for z in windows) for i, j in combinations(range(3), 2))


def certificate():
    data = cycle()
    root = (28,)+(0,)*27
    assert len(set(data)) == len(data) == 7520
    assert data[7520-27] == root
    assert tuple(sorted(TIMES)) == CUTS
    for k, t in enumerate(TIMES):
        assert vertex(k) == data[t]
        assert CUTS.index(t) % 2 == k.bit_count() % 2
    skip = removed()
    assert len(skip) == 1876 and data.index(root) not in skip
    assert sum(x[-1] for x in data) == 78
    for a, b in ARCS:
        assert all(not data[t][-1] for t in range(a-765, b+876))
        assert all(data[t][-3:] == (0, 0, 0) for t in range(a-295, b+404))
    windows = histories(data)
    for i in range(3):
        for k, v in enumerate(windows):
            assert v[i] == windows[k & (4 >> i)][i]
    starts = [windows[TIMES.index(t)] for t in CUTS[::2]]
    ends = [windows[TIMES.index(t)] for t in CUTS[1::2]]
    assert pair_histograms(starts) == pair_histograms(ends)
    return len(data)-len(skip)
