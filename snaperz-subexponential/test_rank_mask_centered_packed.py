"""A centered flux ambiguity in a single packed lap of width 49."""

from collections import Counter

from rank_mask_conflicts import predict
from rank_strip_entropy import collisions
from test_rank_charge_seventeen import inverse


def test_centered_flux():
    n = 49
    start, stop = 25844, 264563
    lo, hi = -104, 450
    root = x = (n,) + (0,) * (n - 1)
    first, second = [], []
    for t in range(stop + hi + 2*n + 1):
        assert not t or x != root
        if start + lo - 1 <= t <= start + hi + 2*n:
            first.append(x)
        if stop + lo - 1 <= t <= stop + hi + 2*n:
            second.append(x)
        x = inverse(x)

    def supports(row):
        return tuple(map(bool, row[33:38]))

    def flux(row):
        return row[35] * (row[36] == 0) - (row[35] > 0)

    common = []
    differences = {}
    def last_site(rows, offset):
        j = 36
        for t in range(offset+1, offset+2*n+1):
            row = rows[t-lo+1]
            assert row[j] > 0
            if j+1 == n or row[j+1] == 0:
                if row[j] == 1:
                    return j
                j += 1
        raise AssertionError("path exceeded the lifetime bound")

    endpoints = Counter()
    records = []
    for i in range(lo-1, hi+2):
        x, y = first[i-lo+1], second[i-lo+1]
        agree = supports(x) == supports(y)
        masks = ((collisions(x) ^ collisions(y)) >> 34) & 15
        assert agree == (lo <= i <= hi) == (masks == 0)
        if agree:
            common.append((supports(x), flux(x), flux(y)))
            if flux(x) > 0:
                assert flux(y) > 0
                a, b = last_site(first, i), last_site(second, i)
                endpoints[flux(x), a, flux(y), b] += 1
                records.extend(((i % 21, flux(x), a), (i % 21, flux(y), b)))
            if flux(x) != flux(y):
                differences[i] = flux(x), flux(y)

    assert len(common) == 555
    assert common[:-21] == common[21:]
    assert differences == {
        i: (1, 2) if i % 21 == 0 else (2, 1)
        for i in range(lo, hi + 1)
        if i % 21 in (0, 10)
    }
    assert len(differences) == 52
    assert differences[178] == (2, 1)
    assert min(178 - lo, hi - 178) == 272
    assert endpoints == {
        (1, 37, 1, 38): 52,
        (2, 38, 2, 39): 54,
        (2, 38, 1, 38): 26,
        (1, 37, 2, 39): 26,
    }
    assert predict(records)[1] == 26
