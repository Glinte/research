"""Compare the cyclic launch statistic with attaching one actual mark."""

from collections import Counter
from fractions import Fraction

from paired_launch import bounds, census, dyck, endpoints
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
