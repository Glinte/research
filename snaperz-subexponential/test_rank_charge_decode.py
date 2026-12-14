"""Exercise the local charge decoder on real, incomplete and repeated laps."""

import pytest

from local_history_words import Words
from rank_charge_decode import decode
from test_rank_clock_predict import adjusted, cycle


def check(rows, r, copies=0):
    n = len(rows[0])
    sites = range(r - 6, r + 1)
    masses = [adjusted(rows, i) for i in sites]
    initial = tuple(m[0] for m in masses)
    counts = tuple(m - sum(rows[0][:i]) for m, i in zip(initial, sites, strict=True))
    w = Words()
    p = len(rows)
    root = w.build(tuple(m[t] - m[t - 1] for m in masses) for t in range(1 - p, 1))
    for _ in range(copies):
        root = w.join(root, root)
    decoded = decode(n, w, root, initial, counts)
    assert counts in decoded.ends
    expected = w.build(sum(row[:r]) for row in rows[1:] + rows[:1])
    for _ in range(copies):
        expected = w.join(expected, expected)
    assert decoded.output == expected
    return decoded


def test_packed():
    for n in range(8, 17):
        rows = cycle((n,) + (0,) * (n - 1))
        for r in range(7, n):
            start = r % len(rows)
            check(rows[start:] + rows[:start], r)


def test_compressed_repetition():
    result = check(cycle((21,) + (0,) * 20), 15, 60)
    assert len(result.ends) > 1
    assert result.entries < 10_000


def test_invalid_or_empty_input():
    w = Words()
    start = (8,) * 7
    zero = (0,) * 7
    assert decode(8, w, 0, start, zero).output == 0
    with pytest.raises(ValueError, match="no compatible"):
        decode(8, w, w.letter((0, -1, 0, 0, 0, 0, 0)), start, zero)
    with pytest.raises(ValueError, match="initial"):
        decode(8, w, 0, zero, start)
