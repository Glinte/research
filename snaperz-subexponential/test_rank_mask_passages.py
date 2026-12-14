"""Audit hidden flux differences in exactly equal one-sided mask strips."""

from itertools import pairwise, product

from arithmetic_return_family import inverse_sweep
from rank_mask_passages import alternatives, current, passage, widest, zero_shift
from rank_strip_entropy import collisions
from snaperz import states
from test_rank_block_mass import lap


def check_path(rows, edge, width, time, baseline):
    select = ((1 << (width+2)) - 1) << (edge-width-1)
    masks = [collisions(x) & select for x in rows]
    path = passage(masks, edge, width, time)
    assert path and path[0][1] == edge-width and path[-1] == (time, edge-1)
    difference = current(rows[time], edge)-current(baseline[time], edge)
    assert difference
    for t, j in path:
        assert rows[t][j] and baseline[t][j]
        assert rows[t][j]-baseline[t][j] == difference
    for (t, j), (u, k) in pairwise(path):
        assert u == t + 1 and k == j + int(rows[t][j+1] == 0)


def test_packed_examples():
    for n, b in ((27, 3), (29, 1), (30, 0), (34, 2)):
        rows = lap(n)
        size, example = widest(rows)
        assert size == b
        if not b:
            continue
        edge, a, d = example
        a_rows, d_rows = [
            [rows[(t+j) % len(rows)] for j in range(-2*n-1, 2)]
            for t in (a, d)
        ]
        select = ((1 << (b+2)) - 1) << (edge-b-1)
        assert all((collisions(x)^collisions(y)) & select == 0
                   for x, y in zip(a_rows, d_rows))
        check_path(a_rows, edge, b, 2*n+1, d_rows)


def test_all_short_histories():
    for n in range(4, 9):
        histories = []
        for x in states(n):
            history = [x]
            for _ in range(2*n+2):
                history.append(inverse_sweep(history[-1]))
            histories.append(history)
        for edge in range(2, n):
            for b in range(1, edge):
                select = ((1 << (b+2)) - 1) << (edge-b-1)
                seen = {}
                for rows in histories:
                    key = tuple(collisions(x) & select for x in rows)
                    earlier = seen.setdefault(key, rows)
                    if current(rows[-2], edge) != current(earlier[-2], edge):
                        check_path(rows, edge, b, 2*n+1, earlier)


def test_emission_rank():
    for n in range(2, 19):
        rows = lap(n)
        masks = list(map(collisions, rows))
        p = len(rows)
        for edge in range(1, n):
            for offset in (-5, 0, 7):
                # Ordinary origin 3 relative to the root, reflected at 3-offset.
                zeros = [j for j in range(-10, p+3*n+11)
                         if not (masks[(offset-3-j) % p] >> edge) & 1]
                shifts = set()
                q = 0
                for t in range(p):
                    row = rows[(t+3) % p]
                    f = current(row, edge)
                    if f < 0:
                        continue
                    s = zero_shift(zeros, row, edge, t, offset, q)
                    shifts.add(s)
                    assert zeros[q+s+1] - zeros[q+s] == f+1
                    q += 1
                assert len(shifts) == 1


def test_translated_mismatches():
    shifts = (0, 2, 3, 5)
    for word in product(range(2), repeat=11):
        for a, b in pairwise(shifts):
            q = 0  # use signed indices on the cyclic word
            if word[q+a] == word[q+b]:
                continue
            for d, (u, v) in zip(shifts, alternatives(q, a, b, shifts)):
                assert word[u+b] == word[v+a]
                assert word[u+d] != word[u+b] or word[v+d] != word[v+a]


def test_two_sided_passages():
    from rank_mask_passages import crossing
    from support_wave import background

    n = 48
    rows = []
    for start in (4, 5):
        row = [background(n-1, 0, i) for i in range(n)]
        row[start] += 2
        history = [tuple(row)]
        for _ in range(60):
            history.append(inverse_sweep(history[-1]))
        rows.append(history)
    x, y = rows
    masks = list(map(collisions, x))
    assert masks == list(map(collisions, y))
    edge = 20
    times = [t for t in range(25, 36)
             if current(x[t], edge) != current(y[t], edge)]
    assert len(times) == 2
    for b in range(1, 12):
        select = ((1 << (2*b+2)) - 1) << (edge-b-1)
        for t in times:
            difference = current(x[t], edge) - current(y[t], edge)
            path = crossing([m & select for m in masks], edge, b, t)
            assert path and path[0][1] == edge-b and path[-1][1] == edge+b-1
            assert (t, edge-1) in path and (t+1, edge) in path
            for u, j in path:
                assert x[u][j] and y[u][j]
                assert x[u][j]-y[u][j] == difference
    assert widest(lap(27), centered=True) == (0, None)
