"""Recover signed birth charges or an adjusted terminal from positive tags."""

from fractions import Fraction
from itertools import pairwise, product

from arithmetic_return_family import inverse_sweep
from rank_native_collision import HEIGHT
from test_rank_block_mass import lap


def recover(n, direct, reverse, initial, record, *, mixed=False):
    """Use reversed drop tags for ordinary mass, reversed birth tags for mixed.

    If the direct list starts at A, the reverse list starts at -1-A.
    The input record is the maximum of the relative clock through tick -1.
    """
    assert len(reverse) == len(direct) + n
    marked = {}
    for j, value in enumerate(reverse):
        if value:
            level = j - value if mixed else j
            assert level not in marked
            marked[level] = value

    mass = [initial]
    for t, rise in enumerate(direct):
        clock = t + n - mass[-1]
        fall = marked.get(clock, 0) if clock > record else 0
        assert not rise or not fall
        mass.append(mass[-1] + rise - fall)
        record = max(record, clock)
    return mass


def episodes(rows, i):
    """Start at a packed root and read through the transition back to it."""
    terms = []
    opened = None
    for t, (x, after) in enumerate(zip(rows, rows[1:] + rows[:1], strict=True)):
        if not x[i] and after[i]:
            opened, h, b = t, after[i], 0
        if x[i]:
            b += bool(x[i - 1])
            if not after[i]:
                terms.append((opened, t, h, b))
                opened = None
    assert opened is None
    return terms


def check_packed(n):
    rows = lap(n)
    length = len(rows)
    for i in range(1, n):
        terms = episodes(rows, i)
        mass = [sum(x[:i]) for x in rows]
        mixed = mass.copy()
        starts, drops = [0] * length, [0] * length
        by_start = {s: (e, h, b) for s, e, h, b in terms}
        previous = None
        for s, e, h, b in terms:
            reflected = (mass[s] - n - s - 1 - (e - s) - (h - b)) % length
            assert by_start[reflected] == ((mass[s] - n - s - 1) % length, b, h)
            for t in range(s + 1, e + 1):
                mass[t] = mass[s] + b - h
                mixed[t] = mass[s] + max(b - h, 0)
            if b <= h:
                continue
            d = starts[s] = drops[e] = b - h
            size = e - s + 1
            if n % 2 == 0:
                assert d % 2 == size % 2 == 0 and (s + i) % 2
            assert size >= d + 2
            if previous is not None and s <= previous + 2:
                assert size >= d + 4
            if size == d + 2:
                for j in (i - 1, i + 1):
                    if 0 < j < n:
                        assert all(
                            rows[t][j] or not rows[(t + 1) % length][j]
                            for t in range(s, e + 1)
                        )
            previous = e if size == d + 2 else None

        for tags in starts, drops:
            hits = [t for t, d in enumerate(tags) if d]
            if hits:
                minimum_gap = 4 if n % 2 == 0 else 3
                gaps = [
                    b - a
                    for a, b in zip(hits, hits[1:] + [hits[0] + length], strict=True)
                ]
                assert min(gaps) >= minimum_gap
                assert all(
                    gaps[i - 1] > minimum_gap or d >= minimum_gap + 2
                    for i, d in enumerate(gaps)
                )

        for is_mixed, source, answer in ((False, drops, mass), (True, starts, mixed)):
            for a in range(min(length, 11)):
                record = max(t + n - answer[(a + t) % length] for t in range(-n - 1, 0))
                k = length if not a else min(2 * n, length)
                first = [starts[(a + t) % length] for t in range(k)]
                other = [source[(-a - 1 - t) % length] for t in range(k + n)]
                got = recover(n, first, other, answer[a], record, mixed=is_mixed)
                assert got == [answer[(a + t) % length] for t in range(k + 1)]

        prefix = (n,) + (0,) * i
        for t, row in enumerate(rows):
            assert prefix[:-1] == row[:i]
            assert bool(prefix[-1]) == bool(row[i])
            update = inverse_sweep(prefix)
            charge = mixed[(t + 1) % length] - mixed[t]
            prefix = update[:-1] + (update[-1] + charge,)
        assert prefix == (n,) + (0,) * i


def check_rods():
    for c, base in ((2, Fraction(1919, 1000)), (1, Fraction(1498, 1000) ** 2)):
        z = 1 / base
        minimum = z ** (c + 1) / (1 - z)
        all_rods = minimum / (1 - z)
        ordinary = z + all_rods - minimum
        after = z**c * (1 + sum(z**i for i in range(c)) * all_rods)
        assert ordinary + minimum * after < 1
        g = c + 1
        base = Fraction(1428, 1000) if c == 2 else Fraction(1254, 1000) ** 2
        z = 1 / base
        assert (z ** (g + 1) + z ** (2 * g + c)) / (1 - z) < 1


def check_native_bits():
    for r, (slot, amplitude) in enumerate(((13, 2), (17, 4), (15, 2), (15, 2))):
        for bit, next_bit in product(range(2), repeat=2):
            heights = HEIGHT[r][bit] + HEIGHT[r][next_bit] + "0"
            flux = [int(a) - int(b) for a, b in pairwise(heights)]
            h = flux[slot]
            hit = False
            if h > 0:
                end = next(t for t in range(slot + 1, 48) if flux[t] > 0)
                hit = flux[slot + 1 : end].count(-1) - h == amplitude
            assert hit == bool(bit and (r or not next_bit))


if __name__ == "__main__":
    check_rods()
    check_native_bits()
    for width in range(2, 29):
        check_packed(width)
    print("Both decoders and the positive pulse bounds passed through width 28.")
