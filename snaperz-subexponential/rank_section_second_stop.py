"""Verify the second threshold obstruction for the delay-thirteen programs."""

from itertools import pairwise, product

from rank_section_carry import BLOCKS, GUARD, prefix, program
from test_rank_charge_seventeen import inverse


def lists(digits):
    gaps, ticks, holes = program(digits)
    active = [k for k in range(len(gaps)) if ticks[k + 1] - 14 in holes]
    h, b = [], []
    for k in active:
        j = (k - 13) % len(gaps)
        h.append(gaps[j] - 4 + 30 * (ticks[j + 1] % 468 == 452))
        b.append(gaps[k] - 4 + 30 * (ticks[k] % 468 == 452))
    a = [1 + 4 * ((k - active[i - 1]) % len(gaps) - 1) for i, k in enumerate(active)]
    assert set(a) <= {1, 5}
    m = [x + y + 2 for x, y in zip(a, b)]
    star = [x + h[i - 1] + 2 for i, x in enumerate(a)]
    return m, star, active


def check_markers():
    for left, right in product((GUARD, BLOCKS[1]), repeat=2):
        m, star, active = lists(left + right)
        n = len(lists(left)[0])
        assert active[n] == len(program(left)[0])
        v = [j for j, x in enumerate(star[n:]) if x > 5]
        expected = [0] if left == BLOCKS[1] else []
        if right == GUARD:
            expected += [13]
        else:
            expected += [*range(13, 266, 12), 82, 151, 220]
            assert [j for j, x in enumerate(m[n : n + 71]) if x > 5] == [
                0,
                13,
                25,
                37,
                49,
                61,
                70,
            ]
        assert v == sorted(expected)


def check_skip():
    # The all-six block already has a stop at 28, followed by a sole
    # discharge at 30 and then a successful move from 31 to 32.
    gaps, ticks, holes = program(GUARD)
    x = prefix(6) + tuple(0 if t in holes else 3 - (t - 1 in holes) for t in range(470))
    rows = []
    for _ in range(468):
        rows.append(x[:34])
        x = inverse(x)[:-1]
    stars = [gaps[k - 12] - 1 + 30 * (k == 11) for k in range(len(gaps))]
    for j in range(2, len(gaps)):
        e = ticks[j + 1] - 11
        assert all(not rows[e - i][28 + i] for i in range(5))
        assert sum(rows[e - 3][:31]) - sum(rows[e][:28]) == (
            stars[j] + stars[j - 1] - 4
        )
        assert sum(rows[e - 4][:32]) - sum(rows[e - 3][:31]) == stars[j - 2] - 1
    for a, b in pairwise(sorted(holes)):
        assert all(rows[t][31] for t in range(a + 1, b))


if __name__ == "__main__":
    check_markers()
    check_skip()
    print("Both marker lists, the three-site skip and the one-site move passed.")
