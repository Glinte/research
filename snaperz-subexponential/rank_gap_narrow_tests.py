"""Check the three controllers and lift the short schedule physically."""

import unittest

from carry_return_activation import positions
from rank_cover import contacts
from rank_gap_narrow import PULSES, Z, local, pulses, section, tree
from snaperz import sweep


class NarrowTests(unittest.TestCase):
    def test_tail(self):
        for j, (x, k) in enumerate(PULSES):
            traces = list(local(x, k))
            self.assertEqual(traces[-1], (x,)+Z+(0,)*x)
            for level in range(3):
                hits = []
                for t, y in enumerate(traces):
                    p = positions(y)
                    if contacts(p) >> (len(p)-3+level) & 1:
                        hits.append(t)
                if level == j:
                    self.assertEqual((hits[0], hits[-1]), ((3, 14), (5, 12), (10, 25))[j])
                elif level > j:
                    self.assertFalse(hits)
                else:
                    self.assertTrue(hits)

    def test_cost(self):
        for g in (4096, 16384, 65536):
            events = list(pulses(g))
            first = (3, 5, 10)
            last = (14, 12, 25)
            scales = []
            for j in range(3):
                spans = []
                for i, (start, tag) in enumerate(events):
                    length = len(tree(j))
                    if tag == j and tuple(t for _, t in events[i:i+length]) == tree(j):
                        spans.append(events[i+length-1][0]+first[j]-start-last[j])
                self.assertEqual(set(spans), {(g+7, 5*g+84, 13*g+243)[j]})
                scales.append(min(spans).bit_length()-1)
            self.assertEqual(scales, [g.bit_length()-1+i for i in (0, 2, 3)])

    def test_physical(self):
        # A shorter gap than in the theorem keeps the literal lift small.
        g = 64
        row, offset = section(g)
        n = len(row)
        self.assertEqual(sum(row), n)
        self.assertTrue(all(x <= j for j, x in enumerate(positions(row))))
        for _ in range(offset):
            row = sweep(row)
        prior = [-1]*n
        labels = []
        marked = {3, 5, 6, 9, 11, 12, 13}
        for i, (start, j) in enumerate(pulses(g)):
            x, k = PULSES[j]
            block = list(local(x, k))
            for t in range(len(block)+g):
                expected = block[t] if t < len(block) else block[0]
                self.assertEqual(row[offset:offset+len(expected)], expected)
                self.assertFalse(any(row[offset+len(expected):]))
                p = positions(row)
                c = n-3+j
                s = prior[c]
                for cut in range(1, n):
                    if p[cut]-p[cut-1] <= 1:
                        prior[cut] = start+t
                if t == (3, 5, 10)[j]:
                    labels.append((j, p[c-1]-offset))
                    if i in marked:
                        self.assertEqual(start+t-s, (g+7, 5*g+84, 13*g+243)[j])
                        self.assertGreater(min(prior[1:c+1]), s)
                        if c+1 < n:
                            self.assertLessEqual(prior[c+1], s)
                row = sweep(row)
        self.assertEqual(labels, [(j, 2+2*j) for j in tree(2)])
