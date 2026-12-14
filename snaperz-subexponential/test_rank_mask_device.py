"""Finite certificate for both reflected loops of the seven-site strip."""

from itertools import product

from rank_mask_device import START, dual_pair, piles, pulse, reflect, run


def check(rows):
    x = list(map(piles, rows))
    n = len(rows)
    assert min(map(min, rows)) >= -20 and max(map(max, rows)) <= 20
    mask = []
    for t, v in enumerate(x):
        f = [a - b for a, b in zip(rows[t], rows[(t + 1) % n])]
        assert all(0 <= a <= 10 for a in v)
        assert all(f[i] == v[i - 1] * (not v[i]) - bool(v[i - 1]) for i in range(1, 7))
        assert f[7] in ([-1, v[6] - 1] if v[6] else [0])
        mask.append(int(f[7] == -1))
        if not t % 2 and v[6]:
            assert f[7] == -1 and v[6] % 2
        for j in range(1 - t % 2, 7, 2):
            a = v[j - 1] if j else int(bool(v[0]) and bool(x[t - 1][0]))
            assert (not a and v[j] % 2 == 0) or (a % 2 == v[j] % 2 == 1)
        if not v[0]:
            assert t % 2 == 0 and 2 <= f[0] <= 8 and f[0] % 2 == 0
        else:
            assert f[0] == -int(bool(x[t - 1][0]))
    holes = [i for i, v in enumerate(x) if not v[0]]
    assert holes[0] == 0
    assert all(4 <= a - b <= 10 for a, b in zip(holes[1:] + [n], holes))
    return holes, mask


def endpoint(rows, t):
    j = 0
    for u in range(t + 1, len(rows)):
        v = piles(rows[u])
        if j == 6:
            return j, u
        if not v[j + 1]:
            if v[j] == 1:
                return j, u
            j += 1
    raise AssertionError("did not finish inside pulse")


def test_pulse():
    for bit in (0, 1):
        rows = run(pulse(bit))
        assert len(rows) == 68 and piles(rows[0]) == START
        check(rows)
        assert rows[30][0] - rows[31][0] == 4 + 2 * bit
        assert endpoint(rows, 30) == ((3, 42), (6, 55))[bit]


def test_reflected_tiles():
    tiles = []
    for bit in (0, 1):
        a, b = dual_pair(bit)
        assert len(a) == len(b) == 234
        assert a[:20] == b[:20] and a[-20:] == b[-20:]
        assert reflect(b) == a
        tiles.extend([a, b])
        assert len(check(b)[0]) == 47
    assert check(tiles[0]) == check(tiles[2])
    holes = check(tiles[0])[0]
    assert len(holes) == 47 and holes[24] == 118
    for a, b in product(tiles, repeat=2):
        assert a[:20] == b[:20] and a[-20:] == b[-20:]
        check(a + b)
    for bits in product(range(2), repeat=2):
        rows = [row for i in bits for row in tiles[2 * i]] + [
            row for i in reversed(bits) for row in tiles[2 * i + 1]
        ]
        for t, x in enumerate(rows):
            for j, h in enumerate(x):
                for v in range(-20, 21):
                    assert (h >= v) == (rows[(v - t) % len(rows)][j] >= v)


def test_marker_and_rigid_extension():
    from bisect import bisect_right
    from itertools import pairwise

    tiles = []
    for bit in (0, 1):
        for i, tile in enumerate(dual_pair(bit)):
            assert [
                j for j, v in enumerate(tile) if piles(v) == (4, 0, 0, 0, 2, 0, 0)
            ] == ([49] if not i else [])
            tiles.append(tile)
    rows = tiles[0] + tiles[2] + tiles[3] + tiles[1]
    T, _ = check(rows)

    def hole(q):
        a, b = divmod(q, len(T))
        return len(rows) * a + T[b]

    def height(t, j):
        a, b = divmod(t + j, len(rows))
        q = a * len(T) + bisect_right(T, b) - 1
        d = t + j - hole(q)
        v = j - q
        return (
            hole(q) + hole(v) - 2 * j + (max(d, 2) + hole(v - 1) - hole(v) if d else 0)
        )

    for t, row in enumerate(rows):
        assert height(t, 0) == row[0]
        u = [height(t, j) for j in range(-9, 1)]
        x = [b - a for a, b in pairwise(u)] + list(piles(row))
        for j in range(-8, 1):
            flux = x[j + 8] * (not x[j + 9]) - bool(x[j + 8])
            assert flux == height(t, j) - height(t + 1, j)
            for h in range(height(t, j) - 2, height(t, j) + 3):
                assert (height(t, j) >= h) == (height(h - t, j) >= h)
