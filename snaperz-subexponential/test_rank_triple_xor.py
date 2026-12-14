"""Audit the two unshifted triple comparisons and the two reflection distances."""

from itertools import product

from test_rank_block_mass import lap


def triple(row, i):
    return int(i + 1 < len(row) and all(row[i - 1 : i + 2]))


def unmask(a, initial, support, first, second):
    """Given T_a XOR T_z and T_c XOR T_z, decode T_z from a short prefix."""
    x = list(initial)
    recovered = []
    for u, v in zip(first, second, strict=True):
        z = u ^ triple([*x, support], a)
        recovered.append(z)
        tc = v ^ z
        flux = [0] + [
            left * (not right) - bool(left)
            for left, right in zip(x, x[1:] + [support], strict=True)
        ]
        if support:
            support = int(not x[-1] or tc)
        else:
            support = int(x[-1] > 1)
        x = [value + flux[i] - flux[i + 1] for i, value in enumerate(x)]
    return recovered


def test_recover_arbitrary_site():
    for n in (10, 15, 20, 21, 22, 23):
        rows = lap(n)
        for start, a, c in product((0, len(rows) - 5), (1, 2), (3, 5)):
            for z in (c + 1, n - 2):
                block = [rows[t % len(rows)] for t in range(start, start + 4 * n)]
                known = [triple(row, z) for row in block]
                first = [triple(row, a) ^ b for row, b in zip(block, known, strict=True)]
                second = [triple(row, c) ^ b for row, b in zip(block, known, strict=True)]
                initial = rows[start]
                assert known == unmask(a, initial[:c], bool(initial[c]), first, second)


def layout(n, m, h, q):
    """Yield center, left anchor and right boundary for each closed neighborhood."""
    w = m + 3
    r = h + q
    base = r - 3 * w
    for band, d in product(range(3), range(9)):
        other = (band + (1 if d >= 3 else -1)) % 3
        shift = d - 3 if d >= 3 else d + 3
        yield base + band * w + d, base + other * w + shift, min(r, n)
    if r < n:
        yield r, r - m, r


def test_two_distances():
    for m in (16, 17, 26, 63, 512):
        w = m + 3
        n = 15 * w + 5
        for h in (8 * w, 9 * w, n - w, n - w + 9, n - 1):
            for q in range(1, w - 7):
                groups = list(layout(n, m, h, q))
                sites = {s for s, _, _ in groups}
                assert len(sites) == len(groups)
                assert min(sites) - 3 * m >= m // 2 and max(sites) < n
                for s, i, r in groups:
                    assert abs(i - s) in (m, 2 * m + 9)
                    assert set(range(i, i + 4)) <= sites
                    assert i + 3 <= h < r <= n
                    assert r - i <= 3 * w
                    if r < n:
                        assert r in sites
                    for j in (*range(i, i + 4), r):
                        if j not in (n, s):
                            gap = abs(j - s)
                            assert gap >= m / 2
                            assert min(abs(gap - a * w) for a in range(1, 4)) <= 8
