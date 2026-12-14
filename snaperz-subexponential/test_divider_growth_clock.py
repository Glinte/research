import unittest
from itertools import product

from divider_growth_clock import (
    ALTERNATING_TAIL,
    LONG_TAIL,
    TAIL,
    Parameters,
    alternating_certificate,
    alternating_count,
    alternating_lift,
    certificate,
    count,
    iterate,
    lift,
    long_count,
    long_lift,
)
from divider_order import _output, _planes, lap


def parameters(digits):
    pair = lap(digits)
    return Parameters(len(digits), pair.slots, pair.pulses)


class ClockTests(unittest.TestCase):
    def test_table(self):
        rows = certificate()
        self.assertEqual(len(rows), 32)
        self.assertEqual(len({s for s, _, _ in rows}), 32)
        self.assertEqual(sum(a for _, a, _ in rows), 596)
        self.assertEqual(sum(b for _, _, b in rows), 599)

    def test_waveforms(self):
        rows = certificate()
        self.check_waveforms(rows, 64)

    def check_waveforms(self, rows, ticks):
        for i, (state, a, b) in enumerate(rows):
            for bit, expected in enumerate((a, b)):
                word = bit*((1 << ticks)-1)
                end = []
                for d in state:
                    end.append((d-word.bit_count()) % 4)
                    word = _output(d, *_planes(ticks, word))
                self.assertEqual(tuple(end), rows[(i+bit) % len(rows)][0])
                self.assertEqual(word.bit_count(), expected)

    def test_long_table(self):
        rows = certificate(LONG_TAIL, 256)
        self.assertEqual(len(rows), 1024)
        self.assertEqual(len({s for s, _, _ in rows}), 1024)
        self.assertEqual(sum(a for _, a, _ in rows), 61525)
        self.assertEqual(sum(b for _, _, b in rows), 61486)
        self.check_waveforms(rows, 256)

    def test_long_iteration(self):
        self.assertEqual(parameters(long_lift((2,))), long_count(1))
        for k in range(100):
            n, p, m = long_count(k)
            self.assertEqual(long_count(k+1), (16*n+20, 262144*p, 61525*p-39*m))
            self.assertEqual(m % 2, 1)
        with self.assertRaises(ValueError):
            long_count(1, Parameters(0, 1, 1))

    def test_alternating_table(self):
        rows = alternating_certificate()
        self.assertEqual(len(rows), 8192)
        starts, mids, idle, active = zip(*rows)
        self.assertEqual(starts[0], ALTERNATING_TAIL)
        self.assertEqual(sum(idle), 2094980)
        self.assertEqual(sum(active), 2094701)
        ends = starts[1:]+starts[:1]
        self.assertEqual(sum(x != y for x, y in zip(mids, ends)), 178)
        self.assertEqual(set(starts), set(mids))

        # Keep one bit per starting state and apply literal simultaneous
        # decrements to all rows in parallel. No prefix sums in time.
        def planes(states):
            return [(sum((d & 1) << j for j, d in enumerate(column)),
                     sum((d >> 1) << j for j, d in enumerate(column)))
                    for column in zip(*states)]

        z = planes(starts)
        for bit, expected, counts in ((1, mids, active), (0, ends, idle)):
            pulses = 0
            for _ in range(1024):
                inputs = [bit*((1 << len(rows))-1)] + [l & h for l, h in z]
                pulses += inputs[-1].bit_count()
                z = [(l ^ b, h ^ (b & ~l)) for (l, h), b in zip(z, inputs)]
            self.assertEqual(z, planes(expected))
            self.assertEqual(pulses, sum(counts))
        with self.assertRaises(ValueError):
            alternating_certificate((3, 0, 0), 4)

    def test_alternating_iteration(self):
        self.assertEqual(parameters(alternating_lift((2,))), alternating_count(1))
        for k in range(100):
            n, p, m = alternating_count(k)
            self.assertEqual(alternating_count(k+1),
                             (32*n+26, 2**23*p, 2094980*p-279*m))
            self.assertEqual(m % 2, 1)
        with self.assertRaises(ValueError):
            alternating_count(2, (0, 1, 1))
        with self.assertRaises(ValueError):
            alternating_count(-1)

    def test_short_sources(self):
        self.assertEqual(iterate(1), TAIL)
        for n in range(4):
            for digits in product(range(4), repeat=n):
                source = parameters(digits)
                if source.pulses % 2 == 0:
                    continue
                word = lift(digits)
                self.assertEqual(parameters(word), count(1, source))

    def test_iteration(self):
        for k in range(100):
            n, p, m = count(k)
            self.assertEqual(count(k+1), (8*n+12, 2048*p, 596*p+3*m))
            self.assertEqual(m % 2, 1)
        word = iterate(2)
        self.assertEqual(parameters(word), count(2))
        with self.assertRaises(ValueError):
            count(1, Parameters(2, 16, 4))


if __name__ == "__main__":
    unittest.main()
