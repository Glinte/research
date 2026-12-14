"""A native Catalan realization of the two delay-thirteen section loops."""

from itertools import accumulate, pairwise, product

from rank_section_binary import markers
from rank_section_endpoints import step
from test_rank_charge_seventeen import inverse

GUARD = "0"
BLOCKS = ("0000", "1000")


def prefix(last):
    """Initial piles through site 30, given the preceding section's last gap."""
    return (18,) + (0,) * 16 + (13 + last,) + (5,) * 10 + (1, 3, 5)


def program(digits):
    q = (1,) * 13
    sections = []
    gaps = []
    ticks = [-16]
    for digit in digits:
        word, q = step(q, 4, 2, int(digit))
        sections.append(word)
        gaps.extend(word)
        for j, g in enumerate(word):
            ticks.append(ticks[-1] + g + 30 * (j == 0))
    z, y = markers(sections, 4, 2)
    assert q == (1,) * 13 and z + list(q) == list(q) + y
    holes = {ticks[k + 1] - 14 for k, bit in enumerate(z) if bit}
    return gaps, ticks, holes


def check_block(last, digits):
    """A fixed-size certificate, with just the support of site 31 supplied."""
    gaps, ticks, holes = program(digits)
    length = 468 * len(digits)
    assert ticks[-1] == length - 16
    assert min(holes) >= 4 and max(holes) <= length - 30
    assert all(t % 2 == 0 for t in holes)
    assert all(b - a >= 6 for a, b in pairwise(sorted(holes)))
    assert len(holes) == {"0": 73, "0000": 292, "1000": 277}[digits]
    assert gaps[-13:-1] == [6] * 12
    assert gaps[-1] == (4 if digits == "1000" else 6)
    vacancies = set(ticks)
    x = prefix(last)
    rows = []
    for t in range(length):
        if t % 468 == 0:
            assert x[:17] == (18,) + (0,) * 16
        # Ten successful moves from site 18, then the stop at 28.
        for i in range(17, 29):
            assert (x[i] == 0) == (t + i - 17 in vacancies)
        if t + 10 in vacancies:
            assert x[28] > 0 and not x[27] and not x[29]
        if t in holes:
            assert x[29] and x[30] >= 5
        rows.append(x)
        x = inverse(x + (int(t not in holes),))[:-1]
    assert x == prefix(gaps[-1])

    # Check every complete episode of site 30 and both clipped ends.
    delayed = [6] * 12 + [last] + gaps
    occupied = set(range(length - 28, length))
    for t in occupied:
        assert rows[t][30] == 2 + min(3, t - (length - 28))
        assert bool(rows[t][29]) == (t >= length - 25)
    for k, (a, b) in enumerate(pairwise(ticks)):
        e = b - 14
        if e not in holes:
            continue
        start = a - 12
        delayed_last = k >= 12 and ticks[k - 12] % 468 == 452
        h = delayed[k] - 4 + 30 * delayed_last
        hits = gaps[k] - 4 + 30 * (a % 468 == 452)
        assert h in (2, 30, 32) and hits in (2, 30, 32)
        assert e - start + 1 == 3 + hits
        for t in range(max(start, 0), e + 1):
            assert rows[t][30] == h + min(3, t - start)
            assert bool(rows[t][29]) == (t >= start + 3)
            occupied.add(t)
    assert occupied == {t for t, row in enumerate(rows) if row[30]}
    assert all(rows[t - 1][30] for t in holes)


def construct(bits):
    """Use one guard section and a common width for all lists of this size."""
    digits = GUARD + "".join(BLOCKS[bit] for bit in bits)
    _, _, holes = program(digits)
    length = 468 * len(digits)
    width = 1214 + 4508 * len(bits)
    row = prefix(6) + tuple(
        0 if t in holes else 3 - (t - 1 in holes) for t in range(length + 2)
    )
    row += (0, width - sum(row))
    row += (0,) * (width - len(row))
    assert all(a >= j for j, a in enumerate(accumulate(row), 1))
    assert min(row) >= 0 and sum(row) == len(row) == width
    for j in range(1, width - 1, 2):
        a, b = row[j : j + 2]
        assert (a == 0 and b % 2 == 0) or (a % 2 and b % 2)
    return row


def check_physical(bits):
    digits = GUARD + "".join(BLOCKS[bit] for bit in bits)
    gaps, ticks, holes = program(digits)
    length = 468 * len(digits)
    x = construct(bits)[: length + 31]
    vacancies = set(ticks)
    for t in range(length):
        assert bool(x[31]) == (t not in holes)
        assert bool(x[17]) == (t not in vacancies)
        x = inverse(x)[:-1]
    assert x == prefix(gaps[-1])


if __name__ == "__main__":
    for last, digits in product((4, 6), (GUARD, *BLOCKS)):
        check_block(last, digits)
    for bits in [(0,), (1,), (1, 0), (0, 1)]:
        check_physical(bits)
    print("Both loop types and both orders passed.")
