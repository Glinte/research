"""Direct finite checks of the attachment weights and moving maximum scan."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise

from paired_launch import dyck, endpoints
from paired_launch_density import histogram, split_choices
from paired_layers import masks, step


def inspect_tape(word, phase, horizon):
    k = word.bit_count()
    schedule = masks(k)
    inputs = []
    first = {}
    start = word, phase
    while True:
        t = len(inputs)
        h = tuple(endpoints(word, phase))
        inputs.append(h[-1])
        for j, (a, b) in enumerate(pairwise(h), 1):
            if b-a <= 2:
                first.setdefault(j, t)
        word = step(word, schedule[phase])
        phase ^= 1
        if start == (word, phase):
            break
    if len(first) != k-1:
        return None
    tick, cut = max(((t, i) for i, t in first.items()), default=(0, 0))
    return tick, cut, inputs, max(inputs[:max(tick, horizon+1)])


def direct_choices(word, phase, horizon):
    tick, cut, _, _ = inspect_tape(word, phase, horizon)
    if tick <= horizon:
        return []
    a = [i for i in range(word.bit_length()) if word >> i & 1][cut]
    left = word % (1 << a)
    right = word >> a
    side = (phase-a) % 2
    _, _, _, peak = inspect_tape(left, phase, horizon)
    level = a-2-peak
    assert level > 0
    return ([((left, phase), level)] + direct_choices(right, side, horizon)
            + direct_choices(left, phase, horizon))


def test_attachment_identity():
    z, b = Fraction(4, 27), Fraction(3, 2)
    for phase in range(2):
        for horizon in (0, 3):
            cost = Counter()
            for k in range(1, 6):
                for word in dyck(k):
                    tape = inspect_tape(word, phase, horizon)
                    if tape is None:
                        continue
                    tick, cut, inputs, peak = tape
                    for j in range(tick, 7):
                        cost[j] += z**k * b**(3*k-2-max(inputs[:j+1]))
                    if tick <= horizon:
                        continue
                    a = [i for i in range(word.bit_length()) if word >> i & 1][cut]
                    _, _, _, lower = inspect_tape(word % (1 << a), phase, horizon)
                    _, _, right, _ = inspect_tape(word >> a, (phase-a) % 2, horizon)
                    level = a-2-lower
                    assert (3*k-2-peak == 3*cut-2-lower-level
                            + 3*(k-cut)-2-max(right[:tick]))
            assert max(cost.values()) <= Fraction(1, 2)


def test_backward_scan():
    for m in range(1, 8):
        for horizon in (0, 3):
            word, phase = (1 << m)-1, (m-1) % 2
            for choices in split_choices(m, horizon):
                phase ^= 1
                word = step(word, masks(m)[phase])
                assert choices == direct_choices(word, phase, horizon)


def test_three_consecutive_choices():
    assert histogram(22, 32, 3) == {0: 38544, 1: 12}
