"""Check spatial products against packed samples and direct enumerations."""

import unittest
from itertools import product

from rank_gap_density import find, observe, scan, section_distance
from rank_gap_root import Event, graph
from rank_gap_word import marks
from rank_release_images import Lap


class DensityTests(unittest.TestCase):
    def test_sample(self):
        for n in range(2, 18):
            lap = Lap(n)
            rows = lap.rows[1:]+lap.rows[:1]
            for t, tick in enumerate(marks(rows)):
                for cut, (r, x) in tick.items():
                    event = Event(cut, x)
                    for mode, s in (("start", r+1), ("middle", (r+t+1)//2), ("end", t)):
                        for h in range(4):
                            expected = tuple(rows[i % len(rows)][:max(0, len(x)-h)]
                                             for i in range(s, s+h+1))
                            self.assertEqual(observe(event, h, mode), expected)

    def test_complete_product(self):
        # The only eligible triples begin at multiples of three. All
        # other triples contain a varying boundary or only fixed interiors.
        samples = [(tuple(y for i, b in enumerate(bits)
                          for y in (i, i+b, i+1)),)
                   for bits in product(range(2), repeat=4)]
        for cut, copies, size in ((3, 1, 4), (5, 1, 3), (6, 4, 2)):
            choices, hits = find(samples, cut, 3, difference=2, copies=copies)
            self.assertEqual(len(choices), size)
            self.assertEqual(len(hits), 2**size)
            for pattern, indices in zip(product(range(2), repeat=size), hits):
                actual = [i for i, (row,) in enumerate(samples)
                          if all((row[v.start:v.start+3],) == v.histories[b]
                                 for v, b in zip(choices, pattern))]
                self.assertEqual(indices, tuple(actual))
                self.assertGreaterEqual(len(actual), copies)
        self.assertFalse(find(samples, 3, 3, difference=3)[0])
        self.assertEqual(len(find(samples[1:], 3, 3)[0]), 3)

    def test_agreement_and_distance_at_every_frame(self):
        samples = [((0, 0, 1), (0, 1, 1)), ((0, 1, 1), (0, 0, 1))]
        self.assertTrue(find(samples, 3, 3, difference=2)[0])
        self.assertFalse(find(samples, 3, 3, staggered=True)[0])
        for changed in ((0, 1, 1), (1, 1, 1)):
            samples[1] = (samples[1][0], changed)
            self.assertFalse(find(samples, 3, 3)[0])

    def test_sections(self):
        lap = Lap(9)
        sections = [s for s in product(range(3), repeat=5)
                    if all(i-j in (0, 1) for i, j in zip(s, s[1:]))]

        def words(history):
            for times in sections:
                row = [history[t][i] for i, t in enumerate(times)]
                yield tuple(min(2, y-x) for x, y in zip(row, row[1:]))

        for i in range(len(lap.rows)-3):
            pair = [tuple(x[-5:] for x in lap.rows[t:t+3]) for t in (i, i+1)]
            expected = min(sum(p != q for p, q in zip(x, y))
                           for x, y in product(*map(words, pair)))
            self.assertEqual(section_distance(*pair, 2), expected)

    def test_packed(self):
        vertices, _ = graph(31)
        choices, (cut, w), hits = scan(vertices, 3, 0)
        self.assertEqual((len(choices), cut, w), (2, 16, 31))
        for pattern, events in zip(product(range(2), repeat=2), hits):
            self.assertTrue(events)
            for event in events:
                self.assertEqual((event.cut, len(event.row)), (cut, w))
                for v, b in zip(choices, pattern):
                    self.assertEqual((event.row[v.start:v.start+3],), v.histories[b])
        self.assertEqual(len(scan(vertices, 3, 1)[0]), 1)
