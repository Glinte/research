"""Cross-check the ordered site queries with literal clamps and erasure."""

from bisect import bisect_left
from unittest import TestCase

from controlled_peak import positions
from defect_front import front
from paired_clamp import advance
from paired_exits import deletions, exits, packed_exits
from paired_layers import masks, step
from snaperz import states, sweep


def physical(x):
    times = []
    seen = set()
    while x and x not in seen:
        seen.add(x)
        x = sweep(x)
        if x[-1]:
            times.append(len(seen))
            x = x[:-1]
    return tuple(times)


def paired(x):
    m = len(x)//2
    phase = (m-1+x[0]) % 2
    word = 0
    for j in reversed(range(m)):
        x = sweep(x)
        word |= 1 << (j+positions(x)[2*j])
    return word, phase


def direct(word, width, phase, limit=None):
    seen = set()
    times = []
    while (word, phase) not in seen and len(seen) != limit:
        seen.add((word, phase))
        out = advance(word, width, phase, 1)
        if out.bit_count() > word.bit_count():
            times.append(len(seen))
        word, phase = out, 1-phase
    return tuple(times)


def periodic(mark_rows):
    length = len(mark_rows)
    times = [[[], []] for _ in range(max(mark_rows).bit_length())]
    for t, row in enumerate(mark_rows):
        for i in range(row.bit_length()):
            if row >> i & 1:
                times[i][t % 2].append(t)

    def first_mark(i, t):
        if i >= len(times) or not (hits := times[i][t % 2]):
            return None
        q, r = divmod(t, length)
        j = bisect_left(hits, r)
        if j == len(hits):
            return (q+1)*length+hits[0]
        return q*length+hits[j]

    return first_mark


class PairedExitsTest(TestCase):
    def test_both_sectors(self):
        partial = False
        for m in range(1, 7):
            for x in states(2*m):
                if front(x) is not None:
                    continue
                code = physical(x)
                partial |= 0 < len(code) < 2*m
                w, phase = paired(x)
                actual = direct(w, 3*m, phase)
                self.assertEqual(actual, tuple(t+j for j, t in enumerate(code)))
                history = [w]
                while True:
                    w = step(w, masks(m)[(phase+len(history)-1) % 2])
                    if w == history[0] and len(history) % 2 == 0:
                        break
                    history.append(w)
                self.assertEqual(deletions(m, phase, periodic(history)), code)
        self.assertTrue(partial)

    def test_arbitrary_histories(self):
        for width in range(1, 7):
            for word in range(1 << width):
                for phase in (0, 1):
                    expected = direct(word, width, phase, 10)
                    for supply in range(32):
                        w = word
                        history = []
                        for t in range(10):
                            history.append(w)
                            bit = supply >> (t//2) & 1
                            w = advance(w, width, (phase+t) % 2, bit)

                        def first_mark(i, t):
                            return next((r for r in range(t, 10, 2)
                                         if history[r] >> i & 1), None)

                        actual = exits(width, phase, first_mark)
                        self.assertEqual(tuple(t for t in actual if t <= 10), expected)

    def test_packed(self):
        for m in range(1, 21):
            for s in range(1, 2*m+1):
                expected = direct((1 << m)-1, m+s, (m-1) % 2)
                self.assertEqual(packed_exits(m, s), expected)
