"""Short word certificates for the weighted interval pairing obstruction."""

from itertools import permutations
import unittest

import period26_code as odd
import period64_code as even
from snaperz import sweep


class IntervalWitnessTests(unittest.TestCase):
    def test_sites(self):
        for module, counts, masses in (
                (odd, {"0": 19, "a": 7, "b": 23}, {"0": 10, "a": 32, "b": 4}),
                (even, {"0": 15, "1": 32, "a": 26}, {"0": 147, "1": 48, "a": 64})):
            for letter in counts:
                rows = module.TABLES[letter]
                self.assertGreater(len(rows[0])-module.Program.height, 14)
                self.assertEqual(sum(14 not in row for row in rows), counts[letter])
                self.assertEqual(sum(row.count(14) for row in rows), masses[letter])

    def test_all_orderings_of_one_group(self):
        for module, letters, length in ((odd, "0ab", 117), (even, "01a", 120)):
            empties = set()
            masses = set()
            histories = set()
            for message in permutations(letters):
                p = module.Program.literal(message)
                self.assertEqual(p.message_end-p.head_width, length)
                x = p.state()
                lap = []
                for t in range(p.period):
                    self.assertEqual(x, p.state(t))
                    lap.append(x)
                    x = sweep(x)
                self.assertEqual(lap[0], x)
                columns = list(zip(*lap, strict=True))
                empties.add(tuple(c.count(0) for c in columns))
                masses.add(tuple(map(sum, columns)))
                histories.add((columns[-1], tuple(p.lifetime(t) for t in range(p.period))))
            self.assertEqual(len(empties), 6)
            self.assertEqual(len(masses), 6)
            self.assertEqual(len(histories), 1)

    def test_padding(self):
        for n in range(24*47, 24*47+117):
            self.assertTrue(any((n-47*r) % 24 == 0 and n >= 47*r for r in range(24)))
        for n in range(8*11, 8*11+30):
            self.assertTrue(any((n-11*r) % 8 == 0 and n >= 11*r for r in range(8)))
