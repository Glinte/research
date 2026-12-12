import unittest
from itertools import product

from divider_growth_clock import TAIL, Parameters, certificate, count, iterate, lift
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
        for i, (state, a, b) in enumerate(rows):
            for bit, expected in enumerate((a, b)):
                word = bit*((1 << 64)-1)
                end = []
                for d in state:
                    end.append((d-word.bit_count()) % 4)
                    word = _output(d, *_planes(64, word))
                self.assertEqual(tuple(end), rows[(i+bit) % len(rows)][0])
                self.assertEqual(word.bit_count(), expected)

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
