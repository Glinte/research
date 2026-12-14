"""Reset words, packed reflection and the overlap exclusions."""

from itertools import islice

from rank_section_restarts import (
    horizons,
    overlaps,
    record,
    recover,
    reset,
    retained,
    sections,
    sources,
)
from snaperz import states
from test_rank_block_mass import lap
from test_rank_charge_seventeen import inverse


def orbit(x):
    while True:
        yield x
        x = inverse(x)


def check(word, root):
    assert recover(record(word), len(word), root) == word
    for i, h in enumerate(word):
        if h:
            w = min(h - 1, len(word) - i - 1)
            assert word[i + 1 : i + 1 + w] == root[:w]
            assert all(j + k <= h for j, k in enumerate(word[i + 1 : i + h], 1))


def test_arbitrary_rows():
    for n in range(2, 9):
        lengths = horizons(n)
        root = [reset(x, 0, lengths) for x in lap(n)[1:]]
        for x in states(n):
            word = [reset(y, 0, lengths) for y in islice(orbit(x), 2 * lengths[-1])]
            check(word, root)


def test_sources_and_root():
    for n in (*range(2, 18), 21, 26, 34):
        rows = lap(n)
        lengths = horizons(n)
        root = [reset(x, 0, lengths) for x in rows[1:]]
        assert recover(record(root), len(root)) == root
        check(root, root)
        for word in sources(rows, lengths):
            check(word, root)


def test_packed_sections():
    n = 41
    lengths = horizons(n)
    rows = lap(n)
    visits = list(sections(rows))
    assert (len(rows), len(visits)) == (382552, 816)
    assert len(list(retained(visits, lengths))) == 799
    letters = [(c, q) for _, c, q in visits]
    for j, (t, c, q) in enumerate(visits):
        assert visits[-j][0] == (16 + c - n - t) % len(rows)
        assert letters[-j] == (c, q)
        d = 0
        while j + d + 1 < len(visits) and visits[j + d + 1][0] < t + lengths[q]:
            d += 1
            assert letters[j + d] == letters[j - d] == letters[d]
        assert visits[j + d][0] + 451 == t + lengths[q]


def test_forced_openings():
    visits = list(sections(islice(orbit((65,) + (0,) * 64), 439773)))
    assert len(visits) == 936
    letters = [(c, q) for _, c, q in visits]
    assert letters[1:5] == [(2, 17), (2, 16), (2, 16), (2, 17)]
    assert visits[4][0] == 2323 - 451
    assert visits[935][0] == 439773 - 451
    assert overlaps(letters[1:5]) == [1, 4]
    assert overlaps(letters[1:]) == [1, 4, 935]
