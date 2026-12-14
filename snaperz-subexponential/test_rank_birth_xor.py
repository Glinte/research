"""Check the directed triangle, even tail parity and the separated placements."""

from itertools import product
from random import Random

from rank_birth_tail import replay_clock, tail
from test_rank_block_mass import lap


def sites(left, right, n):
    group = list(range(left - 6, left + 1)) if left else [right - 1]
    return group + ([right] if right < n else [])


def triangle(bits, s, j, k, d, start, size):
    """Use exactly one sign of d on increasing pairs, including for the X,Y link."""
    p = len(bits[s])

    def xor(i, j, lag, t):
        assert i < j and lag in (0, d)
        return bits[i][(t + lag) % p] ^ bits[j][t % p]

    delta = []
    for t in range(start, start + size):
        x = xor(s, j, 0, t)
        y = xor(s, k, d, t)
        z = xor(j, k, 0, t)
        assert x ^ z == xor(s, k, 0, t)
        assert y ^ z == xor(s, j, d, t)
        assert xor(s, j, 0, t + d) ^ y == xor(j, k, d, t)
        delta.append(x ^ y ^ z)
    result = [bits[s][t % p] for t in range(start, start + min(size, abs(d)))]
    for t in range(abs(d), size):
        result.append(result[t - abs(d)] ^ delta[t if d < 0 else t - d])
    return result


def test_triangle():
    for n in (15, 21, 22, 23):
        rows = lap(n)
        p = len(rows)
        bits = {i: tail(rows, i)[0] for i in range(1, n)}
        for s, d, start in product(range(1, n - 2), (-4, -1, 1, 4), (0, p // 2, p - 9)):
            size = 4 * n + 2
            actual = triangle(bits, s, n - 2, n - 1, d, start, size)
            assert actual == [bits[s][t % p] for t in range(start, start + size)]


def unmask(masked, start_parity, seed):
    key = [seed]
    i = min(site for site, _ in masked)
    for t in range(len(masked[i, False]) - 1):
        site = i if (i + t + start_parity) % 2 else i + 1
        word = masked[site, False]
        key.append(key[t] ^ word[t] ^ word[t + 1])
    return {
        a: [x ^ y for x, y in zip(word, key, strict=True)] for a, word in masked.items()
    }


def test_even_clock():
    for n in (16, 22, 24):
        rows = lap(n)
        p = len(rows)
        data = {i: tail(rows, i) for i in range(1, n)}
        bits = {i: item[0] for i, item in data.items()}
        for i, word in bits.items():
            for t in range(p):
                if (i + t) % 2:
                    assert word[t] == word[(t + 1) % p]
                    assert word[-1 - t] == word[(-2 - t) % p]
        for left, right in ((0, 7), (7, 11), (11, n)):
            chosen = sites(left, right, n)
            for z in set(bits) - set(chosen):
                start = (p - 3 * z) % p
                ticks = range(start, start + 4 * n + 2)
                masked = {
                    (i, rev): [
                        bits[i][(-1 - t if rev else t) % p] ^ bits[z][t % p]
                        for t in ticks
                    ]
                    for i, rev in product(chosen, (False, True))
                }
                known = unmask(masked, start % 2, bits[z][start])
                for i in chosen:
                    word, mass = data[i]
                    q = [m - w for m, w in zip(mass, word, strict=True)]
                    assert known[i, False] == [word[t % p] for t in ticks]
                    assert known[i, True] == [word[(-1 - t) % p] for t in ticks]
                    got = replay_clock(
                        n, q[start], known[i, False][:-n], known[i, True]
                    )
                    assert got == [q[(start + t) % p] for t in range(len(got))]


def test_positions():
    random = Random(538)
    for m in (16, 17, 127):
        n = 20 * m
        for h in (0, 6 * m + 6, n // 2, n - 8 * m - 1, n - 1):
            c = max(6 * m + 6, min(h, n - 8 * m - 1))
            for offsets in [*product((0, m - 1), repeat=7)] + [
                [random.randrange(m) for _ in range(7)] for _ in range(10)
            ]:
                a, b, x, y, f, g, j = offsets
                groups = []
                for l, r in (
                    (c - 4 * m + a, c + 3 * m + b),
                    (c - 2 * m + x, c + m + y),
                ):
                    left = l if h >= c else 0
                    right = r if h <= c else n
                    assert left <= h < right and right - left <= 12 * m + 8
                    groups.append(sites(left, right, n))
                z = c - (m + 1) // 2 + f
                low, high = n - 3 * m + g, n - m + j
                assert high - low >= m
                for i in groups[0] + groups[1]:
                    assert abs(i - z) >= m / 2 and low - i >= m
                assert all(abs(i - j) >= m / 2 for i, j in product(*groups))
