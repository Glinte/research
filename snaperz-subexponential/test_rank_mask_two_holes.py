"""Audit the even two-mask interpolation and its remaining branch."""

from collections import Counter

from rank_birth_positive import episodes
from test_rank_block_mass import lap
from test_rank_mask_interpolation import mask


def test_transfer_bits():
    cases = Counter()
    for n in range(6, 31, 2):
        rows = lap(n)
        p = len(rows)
        for l in range(n - 2):
            for t, x in enumerate(rows):
                if not x[l]:
                    continue
                if (l + t) % 2:
                    assert x[l + 1]
                elif rows[t - 1][l]:
                    assert bool(x[l + 1]) == mask(rows[t - 1], l + 3)
            if not l:
                continue
            terms = episodes(rows, l)
            for k, (t, d, h, b) in enumerate(terms):
                g = t + 1
                a = d - t - b
                z = (t - terms[k - 1][1]) % p
                assert z % 2
                if a >= 3:
                    case = 0
                    bit = mask(rows[g + a - 2], l + 3)
                elif a == 1:
                    case = 1
                    bit = bool(rows[g][l + 1])
                elif z == 1:
                    case = 2
                    bit = mask(rows[g - 3], l)
                else:
                    case = 3
                    bit = h > 1
                assert bit == (rows[d][l] > 1)
                u, v, _, hits = terms[(k + 1) % len(terms)]
                if v - u > hits:
                    assert bit == bool(rows[u + 1][l + 1])
                    cases[case, bit] += 1
    assert len(cases) == 8


def test_neighborhoods():
    for n in range(16, 49, 2):
        for h in range(1, n - 1):
            vertices = range(max(1, h - 7), min(n, h + 5))
            for i in vertices:
                known = {j for j in vertices if 3 <= abs(i - j) <= 8} | {i, 0, n}
                if h - 2 <= i <= h + 3:
                    for low in (i - 2, i + 1):
                        holes = [j for j in (low, low + 1) if 1 <= j < n]
                        if not holes or low > h + 1:
                            continue
                        l = holes[0] - 1
                        assert set(range(max(1, l - 2), l + 1)) <= known
                        assert holes[-1] + 1 in known
                        known.update(holes)
                assert {h, h + 1} <= known
