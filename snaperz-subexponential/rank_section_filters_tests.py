"""Section codecs and the grammar-seam operations."""

from itertools import islice, product

from rank_section_filters import (
    annotate,
    decode,
    encode,
    join_maxima,
    maxima,
    pack,
    templates,
    unpack,
)
from rank_section_restarts import horizons, sections
from test_rank_charge_seventeen import inverse


def packed(n):
    root = x = (n,) + (0,) * (n - 1)
    while True:
        yield x
        x = inverse(x)
        if x == root:
            break


def test_packed():
    earlier = {}
    for n in (17, 18, 19, 21, 26, 32, 33, 34, 36, 41, 56):
        word = tuple(c for _, c, _ in sections(packed(n)))
        code = pack(word, horizons(n))
        earlier[n] = unpack(*code, earlier=earlier)
        assert earlier[n] == word
        if n == 41:
            assert code[:2] == (816, 25)
            assert len(code[-1]) == 791
        if n == 56:
            assert code[:2] == (1972, 40)
            assert len(code[-1]) == 1947


def test_maximal_intervals():
    for widths in product(range(4), repeat=6):
        letters = list(enumerate(widths))
        expected = [
            j
            for j, r in enumerate(widths)
            if all(j == k or abs(k - j) + r > s for k, s in enumerate(widths))
        ]
        assert maxima(letters) == expected
        for split in range(1, len(letters)):
            assert join_maxima(letters, split) == expected


def test_large_template():
    visits = list(sections(islice(packed(65), 439773)))
    word = tuple(c for _, c, _ in visits)
    lengths = [0] * 16 + [451] * 16 + [2323] * 32 + [439773]
    patterns = templates(word, lengths)
    assert set(patterns) == {4, 935}
    small = tuple(c for _, c, _ in sections(islice(packed(64), 439773)))
    assert patterns[935][1] == small[1:]
    for d, (threshold, pattern) in patterns.items():
        assert max(pattern) < threshold
        assert not any(r >= d for _, r in annotate(pattern, patterns))


def test_crossing_intervals():
    patterns = {1: (2, (1,)), 3: (3, (1, 2, 1))}
    words = {0: (), 1: (1,), 3: (1, 2, 1)}
    for word in product((1, 2, 3), repeat=8):
        assert decode(encode(word, patterns), words) == word
        for split in range(1, len(word)):
            both = annotate(word, patterns)
            parts = annotate(word[:split], patterns) + annotate(word[split:], patterns)
            for d in patterns:
                assert (
                    sum(a != b and a[1] == d for a, b in zip(both, parts, strict=True))
                    <= 2
                )
