"""Run with python -m unittest peak_gap_center_test."""

from unittest import TestCase

from crossing_duality import retiming_word
from peak_gap_center import center, full_gap_mass, verify_empty_walls
from peak_gap_portal_test import orbit
from snaperz import reference_count, sweep


class CenterTest(TestCase):
    def compare(self, k, m):
        c = center(k, m)
        trace = list(orbit(k, m))
        self.assertEqual(len(trace), c.period)
        self.assertEqual(trace[c.time], c.state)
        heads = [x for x in trace if x[1] == 0]
        self.assertEqual(len(heads), c.blocks)
        self.assertEqual(heads[len(heads)//2], c.state)
        self.assertEqual([x for x in heads if sweep(retiming_word(x[2:])) == x[2:]],
                         [trace[0], c.state])
        if m == k:
            self.assertEqual(c.midpoint_bit(), reference_count(m)["epsilon"])
        full = [x[-1] for x in trace[1:] if not any(x[1:-1])]
        self.assertEqual(full, [c.full_gap_mass] if c.full_gap_mass else [])
        if k in (*range(3, 12), 13, 14, 17, 18, 19):
            self.assertEqual(c.full_gap_mass, full_gap_mass(k, m))
        for width, count, head in [(2, 2, 2), (4, 4, 4), (8, 8, 6), (16, 112, 14)]:
            if k <= width:
                continue
            visits = sum(x[0] > width and not any(x[1:width+1]) for x in heads)
            self.assertEqual(c.blocks, count * visits)
            if visits % 2:
                self.assertEqual(c.state[0], head)
            else:
                self.assertGreater(c.state[0], width)
                self.assertFalse(any(c.state[1:width+1]))

    def test_centers(self):
        for k in range(3, 29):
            self.compare(k, k)
        for k in (*range(3, 15), 17, 18, 19):
            for m in range(k+1, k+16):
                self.compare(k, m)
        for m in (61, 110, 229, 448, 452):
            for k in (18, 19):
                self.compare(k, m)

    def test_certificates(self):
        verify_empty_walls()
        for k in (*range(3, 12), 13, 14, 17, 18, 19):
            m = 10**120
            self.assertEqual(center(k, m).full_gap_mass, full_gap_mass(k, m))
