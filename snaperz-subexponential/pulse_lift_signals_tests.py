import unittest

import snaperz
from pulse_lift_clock import positions
from pulse_lift_extension import inverse, sweep
from pulse_lift_packets import record
from pulse_lift_reverse import distance
from pulse_lift_signals import age, signals, update, weights
from reverse_erasure import record as reverse_record


class SignalTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(1, 8):
            k = (1,)*(n-1)
            for x in snaperz.states(n):
                y = snaperz.sweep(x)
                beta = []
                for i in range(1, n+1):
                    cost = age(x[:i])
                    beta.append(None if cost is None else -cost)
                w = positions(x)
                for i in reversed(range(1, n+1)):
                    events, core = record(tuple(w.count(j) for j in range(i)))
                    if core:
                        self.assertIsNone(beta[i-1])
                    else:
                        t, c = events[-1]
                        self.assertEqual(beta[i-1], i-1-t+c)
                    w = inverse(w, k)
                update(beta, y, 1)
                for i in range(1, n+1):
                    cost = age(y[:i])
                    self.assertEqual(beta[i-1], None if cost is None else 1-cost)
                paid = reverse_record(x, 1000)
                self.assertEqual(age(x), paid[-1] if paid else None)

    def test_rank_times(self):
        for n in range(2, 20):
            k = (1,)*(n-1)
            w = (0,)*n
            prev = 0
            for t, z in enumerate(signals(n)):
                self.assertEqual((z.rank_time, z.last), (t, w[-1]))
                self.assertEqual(z.distance, distance(w, k))
                self.assertGreaterEqual(z.origin, prev)
                prev = z.origin
                w = sweep(w, k)
            self.assertEqual(w, (0,)*n)

    def test_coarsening(self):
        for n in range(2, 16):
            p, v, fine, coarse = weights(n)
            x = (n,)+(0,)*(n-1)
            origins = []
            for t in range(1, p+1):
                x = snaperz.sweep(x)
                if x[-1]:
                    origins.append(t-reverse_record(x, p)[-1])
            gaps = [v-u for u, v in zip([origins[-1]-p]+origins, origins)]
            self.assertEqual(v, len(origins))
            self.assertEqual(tuple(g for g in gaps if g), coarse)
            self.assertEqual(sum(fine), sum(coarse))
            self.assertEqual(sum(coarse), p)
            self.assertLessEqual(len(coarse), len(fine))

    def test_section(self):
        for n in (17, 18, 19, 21, 25, 28, 29, 32):
            rows = list(signals(n))
            p = len(rows)
            x = (n,)+(0,)*(n-1)
            phases = set()
            for t in range(p):
                if x[:16] == (1,)*16:
                    phases.add(t)
                x = snaperz.sweep(x)
            self.assertTrue(all(z.origin % p in phases for z in rows))
            _, _, fine, coarse = weights(n)
            self.assertGreaterEqual(min(fine), 467)
            self.assertGreaterEqual(min(coarse), 467)


if __name__ == '__main__':
    unittest.main()
