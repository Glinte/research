"""Compare the cyclic launch statistic with attaching one actual mark."""

from collections import Counter
from fractions import Fraction

from paired_launch import bounds, census, dyck, endpoints, packed_sets, packed_splits
from paired_layers import masks, step


def first_joins(word, phase):
    m = word.bit_count()
    schedule = masks(m)
    first = {}
    start = word, phase
    t = 0
    while True:
        h = tuple(endpoints(word, phase))
        for j in range(1, m):
            if h[j] - h[j-1] <= 2:
                first.setdefault(j, t)
        word = step(word, schedule[phase])
        phase ^= 1
        t += 1
        if start == (word, phase):
            return first


def test_by_extension():
    for m in range(1, 6):
        count, waiting, histogram = census(m)
        actual = Counter()
        launches = 0
        for word in dyck(m):
            for phase in range(2):
                first = first_joins(word, phase)
                legal = []
                for a in range(word.bit_length(), 3*m+1):
                    extended = first_joins(word | (1 << a), phase)
                    if len(extended) == m:
                        legal.append(a)
                        launches += extended[m] > 0 and extended[m] == max(extended.values())
                if len(first) == m-1:
                    assert legal == list(range(word.bit_length(), max(legal)+1))
                    actual[3*m-2-word.bit_length(), 3*m-max(legal)] += 1
                else:
                    assert not legal
        assert histogram == actual
        assert waiting == launches
        assert sum(actual.values()) == 2*count


def test_bounds():
    rows = list(bounds(7))
    assert rows[-1][:3] == (7, 4367, 12929)
    assert rows[-1][-1] > Fraction(226, 100)


def forward_splits(m, horizon):
    seen = [[set(), set()] for _ in range(m+1)]
    delayed = [[set(), set()] for _ in range(m+1)]

    def visit(word, phase):
        size = word.bit_count()
        if word in seen[size][phase]:
            return
        seen[size][phase].add(word)
        first = first_joins(word, phase)
        assert len(first) == size-1
        h, cut = max(((t, i) for i, t in first.items()), default=(0, 0))
        if not h:
            return
        a = [i for i in range(word.bit_length()) if word >> i & 1][cut]
        lower = word % (1 << a)
        if h > horizon:
            delayed[cut][phase].add((lower, a))
        visit(lower, phase)
        visit(word >> a, (phase-a) % 2)

    word, phase = (1 << m)-1, (m-1) % 2
    while word not in seen[m][phase]:
        visit(word, phase)
        word = step(word, masks(m)[phase])
        phase ^= 1
    return [(max(map(len, x)), max(map(len, y))) for x, y in zip(seen, delayed)]


def test_packed_splits():
    for m in range(1, 8):
        for horizon in (0, 3):
            assert packed_splits(m, horizon) == forward_splits(m, horizon)


def test_multiple_delayed_attachments():
    tapes, pairs = packed_sets(18, 32)
    assert {a for w, a in pairs[11][1] if w == 89428165} == {29, 30, 32, 33}
    assert max(map(len, tapes[11])) == 68
    assert max(map(len, pairs[11])) == 10
