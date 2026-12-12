import itertools
import unittest

from pulse_lift_extension import sweep
from pulse_lift_span import basin, binary_dimension, duration_codes


class SpanTests(unittest.TestCase):
    def test_complete_binary_span(self):
        for k in ((1,), (1, 1), (2, 1), (3, 1), (1, 1, 1), (2, 1, 1)):
            states, f, h = basin(k)
            n = len(states)
            self.assertEqual(binary_dimension(f, h), n*n-n+1)

    def test_duration_codes(self):
        for k in (*itertools.product((1, 2, 3), repeat=3), (1,)*7, (2,)*5):
            codes = duration_codes(k)
            self.assertEqual(len(set(codes.values())), len(codes))
            parents, _, h = basin(k)
            for u, j in zip(parents, h):
                v = parents[j]
                if u[-1]:
                    self.assertEqual(codes[u][1:], codes[v])
                    self.assertEqual(codes[u][0] == 2, u[-1] == v[-1])
                else:
                    self.assertEqual(codes[u], ())

    def test_tie_coordinates(self):
        for k in (*itertools.product((1, 2), repeat=3), (1,)*6):
            parents, f, h = basin(k)
            states, a, b = basin(k+(1,))
            index = {x: j for j, x in enumerate(states)}
            tie = [index[u+(u[-1],)] for u in parents]
            rev = {q: i for i, q in enumerate(tie)}
            self.assertEqual(set(rev), {j for j, x in enumerate(states)
                                        if x[-1] == x[-2]})
            self.assertEqual(set(rev), {j for j in range(len(states)) if a[j] != b[j]})
            seen = set()
            end = []
            paired = set()
            for i, q in enumerate(tie):
                self.assertEqual(b[q], tie[h[i]])
                t = 1
                seen.add(q)
                r = a[q]
                y = parents[h[i]]
                while r not in rev:
                    seen.add(r)
                    r = a[r]
                    y = sweep(y, k)
                    t += 1
                self.assertEqual(y, parents[rev[r]])
                self.assertNotIn((t, h[i]), paired)
                paired.add((t, h[i]))
                end.append(r)
            self.assertEqual(set(end), set(tie))
            self.assertEqual(len(seen), len(states))


if __name__ == '__main__':
    unittest.main()
