"""Test compressed arch alignment, retiming and blocked stays on genuine laps."""

import unittest

from local_history_words import Words
from paired_arch import expand, observe, synchronize, walks
from pruned_forest import positions


class ArchTests(unittest.TestCase):
    def test_packed(self):
        cases = set()
        for m in range(1, 13):
            paths = walks(2*m)
            ordinary = positions(2*m)
            p = len(paths[0])
            self.assertEqual(p, len(ordinary[1])-1)
            for j, path in enumerate(paths):
                z = observe(paths, j)
                w = Words()
                a = w.build(z.rises)
                arches = synchronize(w, a, w.build(z.durations), z.peak_at_zero)
                other = synchronize(w, a, w.build(z.displacements), z.peak_at_zero, True)
                self.assertEqual(w.common(arches, 0, other, 0, len(z.rises)), len(z.rises))
                data = expand(w, arches, z.initial, z.peak_at_zero, m)
                self.assertEqual(w.size[data], p)
                for t in range(p):
                    h, c = w.at(data, t)
                    self.assertEqual(h, path[t])
                    k = (t+m-1-j) % p
                    self.assertEqual(h-j-int(bool(c)), ordinary[2*j+2][k])
                    peak = h > max(path[t-1], path[(t+1) % p])
                    self.assertEqual(c is not None, peak)
                    if peak:
                        cases.add((z.peak_at_zero, c))
                        y = h-j-1
                        self.assertEqual(y, ordinary[2*j+1][k])
                        self.assertEqual(y, ordinary[2*j+1][k+1])
                        self.assertEqual(c == 2, j > 0 and ordinary[2*j][k+1] == y)
        self.assertEqual(cases, {(v, c) for v in (False, True) for c in range(3)})

    def test_many_copies(self):
        z = observe(walks(8), 3)
        w = Words()
        a, r = w.build(z.rises), w.build(z.durations)
        for _ in range(40):
            a, r = w.join(a, a), w.join(r, r)
        arches = synchronize(w, a, r, z.peak_at_zero)
        path = expand(w, arches, z.initial, z.peak_at_zero, 4)
        self.assertEqual(w.size[path], 30 << 40)
        self.assertEqual(w.common(path, 0, path, 30, w.size[path]-30), w.size[path]-30)
        with self.assertRaises(ValueError):
            last = w.join(w.slice(r, 0, w.size[r]-1), w.letter(0))
            synchronize(w, a, last, z.peak_at_zero)


if __name__ == '__main__':
    unittest.main()
