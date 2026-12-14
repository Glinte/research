"""A centered flux ambiguity in a single packed lap of width 49."""

from rank_strip_entropy import collisions
from test_rank_charge_seventeen import inverse


def test_centered_flux():
    n = 49
    start, stop = 25844, 264563
    lo, hi = -104, 450
    root = x = (n,) + (0,) * (n - 1)
    first, second = [], []
    for t in range(stop + hi + 2):
        assert not t or x != root
        if start + lo - 1 <= t <= start + hi + 1:
            first.append(x)
        if stop + lo - 1 <= t <= stop + hi + 1:
            second.append(x)
        x = inverse(x)

    def supports(row):
        return tuple(map(bool, row[33:38]))

    def flux(row):
        return row[35] * (row[36] == 0) - (row[35] > 0)

    common = []
    differences = {}
    for i, (x, y) in enumerate(zip(first, second, strict=True), lo - 1):
        agree = supports(x) == supports(y)
        masks = ((collisions(x) ^ collisions(y)) >> 34) & 15
        assert agree == (lo <= i <= hi) == (masks == 0)
        if agree:
            common.append((supports(x), flux(x), flux(y)))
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
