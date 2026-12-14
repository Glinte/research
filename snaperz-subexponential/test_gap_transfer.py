import unittest

from itertools import product

from gap_transfer import blocks, gap_graph, lifts
from gap_transfer_bound import verify
from particle_contact_transfer import particle_graph
from periodic_contact_transfer import ContactGraph


def direct_lifts(word):
    """Exhaust every right support. Simulate one cell of the inverse rule."""
    t0, runs = blocks(word)
    s = []
    for h, a, b, k in runs:
        s.extend([0]+[1]*(a+b)+[0]*(k-1))
    s = s[-t0:]+s[:-t0]
    for u in product((0, 1), repeat=len(s)):
        x, target = 0, []
        for j in range(len(s)):
            t = (t0+j) % len(s)
            nxt = (t+1) % len(s)
            if bool(x) != s[t]:
                break
            if not u[t] and u[nxt] != (x > 1):
                break
            if not x and u[t] != u[nxt]:
                break
            target.append(s[t]-x*(1-u[t]))
            x = x*u[t]+s[t]-word[t]
        else:
            if x == 0:
                yield tuple(target[-t0:]+target[:-t0])


class GapTransferTest(unittest.TestCase):
    def test_bound(self):
        self.assertTrue(verify())
        graph = gap_graph(21)
        for word in graph.frontiers[2:]:
            _, runs = blocks(word)
            for j, (h, a, b, k) in enumerate(runs):
                r, i = 0, j
                while runs[i][1] == 0 and r < 5:
                    i = (i-1) % len(runs)
                    if runs[i][3] > 1:
                        r += 1
                        break
                    r += runs[i][2]+1
                next_h, next_a, _, _ = runs[(j+1) % len(runs)]
                if r:
                    if k > 1:
                        self.assertNotIn(r, (2, 4))
                    elif next_a:
                        self.assertLessEqual(next_h, b)
                        self.assertNotIn(r+next_h, (2, 4))
                    else:
                        self.assertEqual(next_h, b)
                elif k == 1 and not next_a:
                    self.assertGreaterEqual(next_h, b)

    def test_right_supports(self):
        for p in range(2, 11):
            for word in gap_graph(p, False).frontiers[2:]:
                self.assertCountEqual(lifts(word), direct_lifts(word))
                self.assertEqual(len(set(lifts(word))), len(list(lifts(word))))

    def test_counts(self):
        for p in range(1, 16):
            expected = particle_graph(p).all_width_summary()
            for quotient in (False, True):
                graph = gap_graph(p, quotient)
                self.assertIsInstance(graph, ContactGraph)
                self.assertEqual(graph.all_width_summary()['coefficients'],
                                 expected['coefficients'])
                for word in graph.frontiers[2:]:
                    _, runs = blocks(word)
                    self.assertEqual(sum(word), 0)
                    for j, (next_h, next_a, _, _) in enumerate(runs):
                        h, a, b, k = runs[j-1]
                        self.assertNotIn(k, (2, 4))
                        self.assertNotIn(a, (2, 4))
                        if k == 1:
                            self.assertTrue(a or next_h <= b)
                            self.assertTrue(next_a or next_h >= b)

    def test_period_21(self):
        graph = gap_graph(21)
        summary = graph.all_width_summary()
        self.assertEqual(summary['status'], 'infinitely_many_widths')
        self.assertEqual(summary['frontiers'], 15811)
        self.assertEqual(summary['successful_frontiers'], 146)
        counts = graph.counts(150)
        for width in range(14, 151, 21):
            self.assertGreaterEqual(counts[width], 21)

    def test_limits(self):
        for key in ('max_frontiers', 'max_lifts'):
            result = gap_graph(7, **{key: 1})
            self.assertIn(result['status'], ('lift_budget', 'frontier_budget'))
            self.assertNotIn('coefficients', result)
            with self.assertRaises(ValueError):
                gap_graph(7, **{key: 0})
        for period in (0, -1, False, 3.2):
            with self.assertRaises(ValueError):
                gap_graph(period)
        with self.assertRaises(ValueError):
            gap_graph(7, rotation_quotient=1)


if __name__ == '__main__':
    unittest.main()
