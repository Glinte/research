"""Check the all-width planar recurrence and common exceptional ticks."""

from itertools import accumulate, combinations_with_replacement
from random import Random

from rank_triple_gates import advance, common_exceptions, gate, isolated_birth
from rank_triple_stream import crossing
from test_rank_birth_mixed import catalan_cycles
from test_rank_block_mass import lap


def heights(x):
    return [p + bool(x[i]) for i, p in enumerate(accumulate(x[:-1]), 1)]


def audit(rows, native=False):
    n = len(rows[0])
    counts = [0, 0]
    for t, row in enumerate(rows):
        prev = rows[t - 1]
        values = [0] + [crossing(row, j) for j in range(1, n)]
        bits = [x == 1 for x in values]
        masses = heights(row)
        gates = []
        for j in range(2, n):
            extra = isolated_birth(prev, row, j)
            assert not (native and extra)
            old = crossing(prev, j) == 1
            base = gate(old, bits[j - 1], bits[j], False)
            opened = gate(old, bits[j - 1], bits[j], extra)
            gates.append(opened)
            counts[0] += extra
            counts[1] += extra and row[j - 1] >= 2
            stay = masses[j - 1] + bits[j]
            diag = masses[j - 2] + 1
            wanted = masses[j - 1] + values[j]
            assert ((min(stay, diag) if base else stay) != wanted) == (
                extra and row[j - 1] >= 2
            )
            if base:
                force_open = row[j - 1] >= 3 and not row[j]
                force_closed = row[j - 1] >= 2 and row[j]
                assert (stay != wanted) == bool(force_open)
                assert (min(stay, diag) != wanted) == bool(force_closed)
        following = rows[(t + 1) % len(rows)]
        assert advance(masses, values[1], bits[2:], gates) == heights(following)
    return tuple(counts)


def test_all_widths():
    for n in range(3, 10):
        for rows in catalan_cycles(n):
            audit(rows)
    observed = {n: audit(lap(n), native=not n % 2) for n in range(3, 30)}
    assert all(observed[n][1] == 0 for n in range(3, 15))
    assert observed[15] == (42, 16)
    assert observed[29] == (1791, 888)


def test_common_exceptions():
    random = Random(749)
    bound = 6
    width = 4
    seen = 0
    for _ in range(12):
        drivers = [
            (
                random.randrange(-4, 2),
                [random.randrange(2) for _ in range(width - 1)],
                [random.randrange(2) for _ in range(width - 1)],
            )
            for _ in range(50)
        ]
        steps = list(common_exceptions(bound, width, drivers))
        assert sum(dirty for _, dirty in steps) <= bound * (width - 1)
        for initial in combinations_with_replacement(range(bound + 1), width):
            values = initial
            loss = 0
            for (base, dirty), driver in zip(steps, drivers, strict=True):
                out = advance(values, *driver)
                delta = out[-1] - values[-1]
                assert delta <= base
                if delta != base:
                    assert dirty
                    seen += 1
                loss += base - delta
                values = out
            assert loss <= initial[-1] - initial[0]
    assert seen
