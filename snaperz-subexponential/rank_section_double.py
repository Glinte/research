"""Verify paired discharges and a long interval of intervening sole drops."""

from itertools import accumulate

from rank_birth_positive import episodes
from rank_section_carry import GUARD, prefix, program
from snaperz import sweep
from test_rank_block_mass import lap
from test_rank_charge_seventeen import inverse


def pairs(rows, i):
    def state(t):
        x = rows[t]
        return 2 if x[i + 1] else int(x[i + 2] > 0)

    chain = []
    for t, e, h, b in episodes(rows, i):
        if e - t - b != 3 or (chain and t != chain[-1][1] + 1):
            chain = []
        if e - t - b != 3:
            continue
        if state(t) == 1:
            chain = [(t, e, h, b)]
            assert state(e + 1) == 2
        elif chain:
            assert state(t) == 2
            chain.append((t, e, h, b))
            if state(e + 1) == 1:
                length = len(chain) - 1
                high = chain[0][2] > 2
                assert high == (b > 2)
                assert high or length <= 2
                for field in (2, 3):
                    cost = sum(term[field] + 2 for term in chain[1:-2])
                    assert cost <= len(rows[0]) - i - 1
                yield high, length
                chain = []


def long_pair():
    _, ticks, holes = program(GUARD)
    x = prefix(6)
    for t in range(ticks[12] - 12):
        x = inverse(x + (int(t not in holes),))[:-1]

    # Start at the high incoming count on site 30. Site 31 is empty.
    last = 61 * 6
    right_holes = {*range(3, last, 6), last + 1, last + 33}
    x += (0, 2) + tuple(
        0 if i in right_holes else 3 - (i - 1 in right_holes)
        for i in range(1, last + 45)
    )
    x += (0,) * (sum(x) - len(x))
    assert sum(x) == len(x) == 1078
    assert all(a >= j for j, a in enumerate(accumulate(x), 1))
    for j in range(1, len(x) - 1, 2):
        a, b = x[j : j + 2]
        assert (a == 0 and b % 2 == 0) or (a % 2 and b % 2)
    rows = [sweep(x), x]
    for _ in range(last + 35):
        rows.append(inverse(rows[-1]))
    assert not rows[0][30] and not rows[-1][30]
    assert list(pairs(rows, 30)) == [(True, 61)]


if __name__ == "__main__":
    long_pair()
    seen = set()
    for width in range(4, 35, 2):
        data = lap(width)
        for site in range(1, width - 2):
            seen.update(pairs(data, site))
    assert {(False, 1), (False, 2), (True, 1), (True, 2)} <= seen
    print("Both endpoint sizes and the 61-step comparison passed.")
