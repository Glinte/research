"""Cross-check the two directions of the local power test."""

import pytest

from rank_mask_diagonals import preceding
from rank_mask_powers import from_support, records
from rank_strip_entropy import collisions
from test_rank_block_mass import lap


def test_root_is_needed_for_index_reversal():
    rows = lap(5)
    assert collisions(rows[2]) == 0
    with pytest.raises(ValueError, match="packed root"):
        records(rows[2:] + rows[:2], 4, 0)


def test_gain_at_radius_zero_needs_the_extra_mask():
    rows = lap(13)
    a, b = 19, 82
    for t in range(-28, 29):
        x, y = rows[(a+t) % len(rows)], rows[(b+t) % len(rows)]
        assert tuple(map(bool, x[7:9])) == tuple(map(bool, y[7:9]))
    assert ((collisions(rows[a]) ^ collisions(rows[b])) >> 9) & 1


def test_reversal():
    for n in range(2, 20):
        rows = lap(n)
        for edge in range(1, n):
            for b in range(min(edge, n-edge)):
                actual = records(rows, edge, b, trace=True)
                assert actual == records(rows, edge, b)
                for q, record in enumerate(actual):
                    assert record == actual[-q].mirror()


def test_strip_margins():
    cases = set()
    for n in (12, 17, 21):
        rows = lap(n)
        masks = list(map(collisions, rows))
        supports = [sum((x > 0) << j for j, x in enumerate(row)) for row in rows]
        margin = 2*n+2
        for edge in range(3, n-2):
            b = 2
            take = ((1 << (2*b+2))-1) << (edge-b-1)
            times = [t for t, m in enumerate(masks) if not (m >> edge) & 1]
            for q, t in enumerate(times):
                if rows[t][edge] or not rows[(t+1) % len(rows)][edge]:
                    continue
                strip = [supports[i % len(rows)] & take for i in range(t-margin, t+margin+1)]
                before, path = from_support(strip, margin, edge, b)
                after = len(path)-before-1
                cases.add((before < b, after < b))
                f = rows[t][edge-1]-1
                if before < b or after < b:
                    assert path[before] == f
                else:
                    assert min(path) == 1
                for d in range(-before, after+1):
                    assert path[before+d]-path[before] == (
                        preceding(masks, edge+d, times[-q]-d)-f)
    assert len(cases) == 4
