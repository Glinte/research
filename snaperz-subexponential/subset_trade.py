"""A 264-phase Boolean trade for the subset chains. See subset-trade.md."""

from collections import Counter

from controlled_peak import positions
from facilitated_sweep import dyck
from snaperz import sweep
from sortable_sweep import permutation
from subset_promotion import chain, promote

# Times from the all-one phase in binary order of the three choices.
TIMES = (63, 161, 265, 231, 207, 173, 277, 375)
CUTS = tuple(sorted(TIMES))
ARCS = tuple(zip(CUTS[::2], CUTS[1::2]))
REMOVED = frozenset(t for a, b in ARCS for t in range(a, b))


def zones(x):
    """Three full records on the 16-site block."""
    w, b = permutation(x), dyck(x)
    s = chain(w)
    data = tuple(zip(s, s[1:], w, positions(x)))
    return (data[:9], b[:18]), (data[9:13], b[18:24]), (data[13:], b[24:])


def event(a, b, i):
    """One staggered rank gate, including both middle vertices."""
    return b[i-1], a[i], b[i], a[i+1]


def initial_record(n):
    """Deletion record from all ones, for the disjoint reflection bound."""
    x = (1,)*n
    word = []
    for _ in range(900):
        x = sweep(x)
        word.append(x[-1])
        if x[-1]:
            x = x[:-1]
    return tuple(word)


def verify():
    x = (1,)*16
    rows = [x]
    for _ in range(435):
        x = sweep(x)
        assert not x[-1]
        rows.append(x)
    assert len(set(rows)) == 436
    assert (16,)+(0,)*15 not in rows
    assert len(REMOVED) == 264
    assert sum(t % 2 for t in REMOVED) == 132
    corners = [zones(rows[t]) for t in TIMES]
    for k, corner in enumerate(corners):
        assert TIMES[k] % 2 == 1
        assert CUTS.index(TIMES[k]) % 2 == k.bit_count() % 2
        for i, zone in enumerate(corner):
            assert zone == corners[k & (4 >> i)][i]

    paths = [chain(permutation(row)) for row in rows]
    for i in range(1, 16):
        counts = Counter(event(paths[t], paths[t+1], i) for t in REMOVED)
        for (u, a, b, v), number in counts.items():
            assert counts[u, b, a, v] == number
            assert number % 2 == 0
    records = [initial_record(n) for n in range(32, 65)]
    assert records[0] == records[-1]
    assert max(map(sum, records)) == 39
    return True


def removed_paths(n):
    """Explicit small-width check including the repeated blocks and end."""
    s = chain(range(n))
    for t in range(max(CUTS)):
        v = promote(s)
        if t in REMOVED:
            yield s, v
        s = v
