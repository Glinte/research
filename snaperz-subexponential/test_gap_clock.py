import unittest
from dataclasses import replace
from itertools import product

from facilitated_sweep import gaps
from gap_clock import Clock, Layer, Weights, advance, lap_clock
from snaperz import reference_count, states, sweep


class GapClockTests(unittest.TestCase):
    def test_action(self):
        for n in range(1, 10):
            for x in states(n):
                self.assertEqual(advance(gaps(x)[:-1]), gaps(sweep(x))[:-1])
        for n in range(1, 7):
            images = {advance(z) for z in product(range(5), repeat=n)}
            self.assertEqual(len(images), 5**n)

    def test_ring(self):
        for q in (2, 4, 8, 16, 32, 64):
            w = Weights(q, binary=True)
            for x in range(1, q):
                self.assertEqual({w.mul(x, y) for y in range(q)}, set(range(q)))
                v = Weights(q, x, binary=True)
                self.assertEqual(v.shift(v.shift(1, 127), -127), 1)
        for q, u, binary in ((1, 1, False), (10, 4, False), (6, 1, True)):
            with self.assertRaises(ValueError):
                Weights(q, u, binary=binary)

    def test_extended_domain(self):
        for n in range(2, 7):
            for w in (Weights(11), Weights(12, 5), Weights(8, 3, binary=True)):
                clock = lap_clock(n, w)
                p = clock.verify()
                counts = 0
                for z in product(range(n+1), repeat=n-1):
                    y = advance(z)
                    before, after = clock.value(z), clock.value(y)
                    self.assertEqual(before is None, after is None)
                    if before is not None:
                        counts += 1
                        delta = w.sub(w.power(sum(y)), p if not any(y) else 0)
                        self.assertEqual(w.add(before, delta), after)
                self.assertEqual(counts, reference_count(n)['period'])

    def test_infinite_domain(self):
        # The five packed states plus all two-cycles with first gap 0 or 1.
        first = (((1, 0),), ((2, 0),))
        a, b = (1, 0), (1, 1)
        end = Layer(((a, b),)*3, ((a, a), (b, a), (b, a)), period=1)
        clock = Clock(Weights(2), (Layer(first, first), end))
        self.assertEqual(clock.verify(), 1)
        for i, j in product(range(4), (*range(6), 10**80)):
            before, after = clock.value((i, j)), clock.value(advance((i, j)))
            if i < 2:
                self.assertEqual(after, before ^ int((i, j) != (1, 0)))
            else:
                self.assertIsNone(before)
                self.assertIsNone(after)
        for k in (-1, 1.5, 2):
            with self.assertRaisesRegex(ValueError, 'high-letter period'):
                Clock(clock.weights, (clock.layers[0], replace(end, period=k))).verify()
        with self.assertRaisesRegex(ValueError, 'high-letter period'):
            Clock(Weights(5, 2), clock.layers).verify()
        # Consistent on the finite prefix, inconsistent at the wrap.
        broken = Layer(end.X+((a, a),), end.Y+((b, b),), period=2)
        with self.assertRaisesRegex(ValueError, 'local exchange'):
            Clock(clock.weights, (clock.layers[0], broken)).verify()

    def test_all_readouts(self):
        for n in range(2, 15):
            target = reference_count(n)
            for m in (2, 6, 17):
                clock = lap_clock(n, Weights(m))
                self.assertEqual(clock.verify(), target['period'] % m)
            q = 1 << n.bit_length()
            parity = 0
            for u in range(1, q):
                w = Weights(q, u, binary=True)
                p = lap_clock(n, w).verify()
                parity ^= w.shift(p, 1-n)
            self.assertEqual(parity, target['epsilon'])

    def test_verifier(self):
        a = lap_clock(6, Weights(17))
        for index in range(len(a.layers)):
            site = a.layers[index]
            # Change a weight used along the all-zero prefix.
            x = (((1, 2),)+site.X[0][1:],)+site.X[1:]
            layers = list(a.layers)
            layers[index] = replace(site, X=x)
            with self.assertRaises(ValueError):
                Clock(a.weights, tuple(layers)).verify()
        with self.assertRaises(ValueError):
            a.value((-1,)*5)
