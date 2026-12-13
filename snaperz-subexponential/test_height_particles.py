import unittest

import cyclic_fuss
import fuss_sweep
import height_particles as hp
import height_rows as hr
from cut_reflection import inverse_sweep
from ring_dynamics import ring_inverse
from snaperz import states
from test_bulk_stationary import compositions


def heights(x):
    a = [0]
    for v in x[:-1]:
        a.append(a[-1]+v-1)
    return tuple(u-min(a) for u in a)


class TestHeightParticles(unittest.TestCase):
    def test_odd_levels(self):
        for branch in range(2):
            cols = list(hr.branch(651, branch))
            for t in range(3, len(cols), 2):
                e = hp.differences(cols[t])
                self.assertTrue(all(v % 2 == 0 for v in e))
                b = hr.back(hr.back(cols[t]))
                self.assertEqual(b, cols[t-2]*(len(e)//len(cols[t-2])))
                out = hp.via_heights(tuple(v//2 for v in e))
                self.assertEqual(tuple(2*v for v in out), hp.differences(b[-2:]+b[:-2]))

    def test_open(self):
        for m in range(1, 8):
            for w in fuss_sweep.words(m, 2):
                y = fuss_sweep.sweep(w, 2)
                for n in (2*m, 2*m+1):
                    if n == 2*m and w[-1] == n-2:
                        continue
                    x = tuple(w.count(j) for j in range(n))
                    self.assertEqual(hp.via_heights(x), tuple(y.count(j) for j in range(n)))
            with self.assertRaises(ValueError):
                hp.via_heights((1, 0)*m)

    def test_ring_crossings(self):
        for n in range(1, 9):
            for x in compositions(n, n):
                h = heights(x)
                a = hp.crossings(h)
                self.assertEqual(hp.differences(a), cyclic_fuss.contact(x))
                self.assertEqual(hp.undo_crossings(a), h)
                for j in range(n):
                    self.assertEqual(tuple(v > j for v in a),
                                     tuple(v > j for v in heights(x)))
                    x = ring_inverse(x)

    def test_open_crossings(self):
        for n in range(1, 9):
            for x in states(n):
                h = heights(x)
                a = hp.crossings(h)
                for j in range(n):
                    self.assertEqual(tuple(v > j for v in a),
                                     tuple(v > j for v in heights(x)))
                    self.assertEqual(h, tuple(max(0, v-j) for v in heights(x)))
                    h = hp.clip(h)
                    x = inverse_sweep(x)
