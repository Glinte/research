"""Check the tail XOR decoder, the two lag choices and the separated placements."""

from itertools import product
from random import Random

from rank_birth_tail import replay_clock, tail
from test_rank_block_mass import lap


def lists(n, strips, extras=None):
    """Each entry is a site, a reflection bit and a lag."""
    result = []
    for a, (left, right) in enumerate(strips):
        sites = list(range(left - 6, left + 1)) if left else [right - 1]
        if right < n:
            sites.append(right)
        group = [(i, rev, 0) for i in sites for rev in (False, True)]
        if extras:
            s, rev, d = extras[a]
            group.extend(((s, rev, 0), (s, rev, d)))
        result.append(group)
    return result


def read(bits, vertex, t):
    i, rev, lag = vertex
    u = t + lag
    return bits[i][(-1 - u if rev else u) % len(bits[i])]


def normalized(a, b):
    """Return kind and lag for the increasing pair, and a time map t -> sign*t+shift."""
    (i, rev, x), (j, other, y) = sorted((a, b))
    assert i < j
    if rev == other:
        return ("A", y - x, -1, -1 - y) if rev else ("A", x - y, 1, y)
    return ("B", y - x, -1, -1 - y) if rev else ("B", x - y, 1, y)


def choices(low, high, u):
    if not u:
        yield None, None
    else:
        for d in (u, -u):
            for omit in ("A", "B"):
                yield ((low, False, d), (high, omit == "A", d)), (omit, -d)


def check_pairs(groups, reference, u, omit, bits=None, distance=1):
    groups = [*groups, [(reference, False, 0)]]
    for v, group in enumerate(groups):
        for other in groups[:v]:
            for a, b in product(group, other):
                i, j = sorted((a[0], b[0]))
                assert j - i >= distance
                kind, lag, sign, offset = normalized(a, b)
                assert abs(lag) in (0, u) and (kind, lag) != omit
                if bits:
                    for t in (0, 1, 7, len(bits[i]) - 1):
                        r = sign * t + offset
                        expected = read(bits, (i, False, lag), r)
                        expected ^= read(bits, (j, kind == "B", 0), r)
                        assert read(bits, a, t) ^ read(bits, b, t) == expected


def decode(masked, start_parity, seed, d):
    """Use only the list XORs and the allowed initial bits."""
    key = list(seed)
    size = len(next(iter(masked.values())))
    if not d:
        i = min(site for site, _, _ in masked)
        for t in range(size - 1):
            site = i if (i + t + start_parity) % 2 else i + 1
            word = masked[site, False, 0]
            key.append(key[t] ^ word[t] ^ word[t + 1])
    else:
        ((s, rev, _),) = (a for a in masked if a[2])
        for t in range(abs(d), size):
            v = t if d < 0 else t - d
            delta = masked[s, rev, d][v] ^ masked[s, rev, 0][v + d]
            key.append(key[t - abs(d)] ^ delta)
    return {
        a: [x ^ y for x, y in zip(word, key, strict=True)] for a, word in masked.items()
    }


def test_decoder():
    for n in (16, 21, 22, 23):
        rows = lap(n)
        p = len(rows)
        data = {i: tail(rows, i) for i in range(1, n)}
        bits = {i: item[0] for i, item in data.items()}
        z = n // 2
        if n % 2 == 0:
            for i, word in bits.items():
                for t in range(p):
                    if (i + t) % 2:
                        assert word[t] == word[(t + 1) % p]
        for u in (1, 4) if n % 2 else (0,):
            for extras, omit in choices(1, n - 1, u):
                for strips in (
                    ((0, 6), (0, 4)),
                    ((0, 4), (n - 2, n)),
                    ((8, 12), (0, 14)),
                ):
                    if any(
                        left and z in range(left - 6, left + 1) for left, _ in strips
                    ):
                        continue
                    groups = lists(n, strips, extras)
                    check_pairs(groups, z, u, omit, bits)
                    for start in (0, p // 2, p - 9):
                        ticks = range(start, start + 4 * n + 2)
                        key = [bits[z][t % p] for t in ticks]
                        for group in groups:
                            hidden = {
                                a: [read(bits, a, t) ^ key[t - start] for t in ticks]
                                for a in group
                            }
                            known = decode(
                                hidden, start % 2, key[: max(1, u)], group[-1][2]
                            )
                            assert all(
                                known[a] == [read(bits, a, t) for t in ticks]
                                for a in group
                            )
                            for i, rev, lag in group:
                                if rev or lag or (i, True, 0) not in known:
                                    continue
                                word, mass = data[i]
                                q = [m - w for m, w in zip(mass, word, strict=True)]
                                got = replay_clock(
                                    n,
                                    q[start],
                                    known[i, False, 0][:-n],
                                    known[i, True, 0],
                                )
                                assert got == [
                                    q[(start + t) % p] for t in range(len(got))
                                ]


def test_positions():
    random = Random(538)
    for m in (16, 17, 127):
        n = 16 * m
        for h in (0, 6 * m + 6, n // 2, n - 6 * m - 1, n - 1):
            c = max(6 * m + 6, min(h, n - 6 * m - 1))
            for offsets in [(0,) * 7, (m - 1,) * 7] + [
                [random.randrange(m) for _ in range(7)] for _ in range(10)
            ]:
                a, b, x, y, f, g, j = offsets
                strips = []
                for l, r in (
                    (c - 4 * m + a, c + 3 * m + b),
                    (c - 2 * m + x, c + m + y),
                ):
                    left = l if h >= c else 0
                    right = r if h <= c else n
                    assert left <= h < right and right - left <= 10 * m + 8
                    strips.append((left, right))
                z = c - (m + 1) // 2 + f
                for extra, omit in choices(1 + g, n - m + j, 1):
                    groups = lists(n, strips, extra)
                    check_pairs(groups, z, 1, omit, distance=m / 2)
