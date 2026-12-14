"""Audit the phase recurrence and its use on a physical moving-hole strip."""

from itertools import accumulate, pairwise, product

from rank_section_binary import markers, min_delay, phases
from rank_section_capacity import construct
from test_rank_charge_seventeen import inverse
from test_rank_section_capacity import block
from test_rank_triple_section import counts, gaps


def test_delay():
    for k in range(1, 8):
        for z, y in product(product(range(2), repeat=k), repeat=2):
            assert min_delay(z, y) == next(
                s for s in range(2, max(2, k) + 1) if z[s:] == y[: max(0, k - s)]
            )


def test_physical_thresholds():
    for step in (1, 2):
        table = counts(step)
        words = [gaps(step, table, i) for i in (0, table[-1] // 2, table[-1] - 1)]
        h = 2 + step
        z, y = markers(words, h, step)
        blocks = [block(set(accumulate(w[:-1], initial=-2))) for w in words]
        # One leading section supplies the first moving vacancy and its history.
        x = construct([2] * 5, [block(()), *blocks], step)
        stop = 4 * 468
        x = x[: stop + 20]
        rows = []
        for _ in range(stop):
            rows.append(x[16:19])
            x = inverse(x)[:-1]
        holes = [t for t in range(452, stop) if not rows[t][1]]
        assert len(holes) == len(z) + 1
        for i, (a, b) in enumerate(pairwise(holes)):
            assert not rows[a - 1][2] and not rows[b - 1][2]
            assert all(x[2] for x in rows[a : b - 1])
            assert (b - a > h) == z[i]
            assert not rows[a][1] and rows[a + 1][1]
            if i >= 2:
                assert (rows[a][2] + 1 > h - 1) == y[i - 2]


def test_constant_sections():
    # An unmarked interior and a single centered long gap.
    for h, jump, word, delay in (
        (3, 1, [3] * 146, 147),
        (4, 2, [4] * 54 + [6] + [4] * 54, 55),
    ):
        words = [word] * 512
        assert min_delay(*markers(words, h, jump)) == delay
        q, values = phases(words, h, jump, delay)
        assert q == 1
        assert values[-1] // (438 + jump) == 511


def test_different_sections():
    for step in (1, 2):
        table = counts(step)
        first = gaps(step, table, 0)
        second = gaps(step, table, table[-1] // 2)
        words = [first, second] * 512
        z, y = markers(words, 2 + step, step)
        delay = min_delay(z, y)
        assert delay > len(z) // 2
        phases(words, 2 + step, step, delay)


def test_small_weights():
    # Exhaust all 4-section strings in small binary alphabets.
    for h, jump, weight in ((2, 1, 12), (3, 2, 19), (4, 2, 20)):
        choices = [
            (h, *middle, h)
            for k in range(weight // h)
            for middle in product((h, h + jump), repeat=k)
            if sum(middle) == weight - 2 * h
        ]
        for words in product(choices, repeat=4):
            z, y = markers(words, h, jump, weight)
            s = min_delay(z, y)
            phases(words, h, jump, s, weight)
            # Check every compatible delay whose overlap covers two sections.
            for delay in range(s, len(z) // 2 + 1):
                if z[delay:] == y[:-delay]:
                    phases(words, h, jump, delay, weight)
