import unittest
from collections import Counter

from cut_time_divider_loop import (count, fixed_counts, loops, minimum, prefixes,
                                   retime, seeds, unrank, witness)
from divider_order import lap, pulses
from frontier_divider import retreat


class DividerLoopTests(unittest.TestCase):
    def test_minima(self):
        for i, stop in enumerate((0, 0, 1, 1, 3, 3, 8, 16)):
            table = fixed_counts(1 << i)
            self.assertEqual(len(table), stop+1)
            for r in range(18):
                self.assertEqual(r <= stop, minimum(r) <= (1 << i))
        self.assertEqual(fixed_counts(64)[-1], 1536)
        self.assertEqual(fixed_counts(128)[-1], 26624)
        for r in range(55):
            self.assertEqual(lap(witness(r)).slots, minimum(r))

    def test_literal_blocks(self):
        # Direct slot dynamics, independent of the pulse transform.
        for block in ("003100323", "013100323", "023100323", "031320323"):
            initial = z = tuple(map(int, "000323"+block*2))
            for t in range(256):
                for i in (5, 14, 23):
                    self.assertEqual(z[i] == 3, t % 64 < 4)
                z = retreat(z)
                self.assertEqual(z == initial, t == 255)

    def test_loop_tables(self):
        self.assertEqual(len(seeds()), 1728)
        self.assertEqual(len(loops()), 144)
        delays = Counter(d for _, d in loops())
        self.assertEqual([delays[i] for i in range(10)],
                         [4, 12, 20, 20, 16, 16, 20, 20, 12, 4])
        self.assertEqual([len(prefixes(i)) for i in range(10)],
                         [1, 3, 12, 12, 24, 24, 72, 72, 144, 144])

    def test_retime(self):
        for d in (0, 1, 19, 61, 62, 63):
            seed = next(z for z, k in seeds() if k == d)
            seen = set()
            for word, delay in loops():
                extension = retime(word, d)
                seen.add(extension)
                p, out = list(pulses(seed+extension))[-1]
                self.assertEqual(p, 256)
                expected = sum(1 << i for i in range(256) if (i-d-delay) % 64 < 4)
                self.assertEqual(out, expected)
            self.assertEqual(len(seen), 144)

    def test_family(self):
        for r in range(6, 50):
            for i in (0, count(r)//2, count(r)-1):
                z = unrank(r, i)
                self.assertEqual(len(z), r)
                result = lap(z)
                self.assertEqual(result.slots, 64 if r < 8 else 256)
                if (r-6) % 9 == 0:
                    self.assertEqual(result.pulses, result.slots//16)
        with self.assertRaises(ValueError):
            unrank(40, count(40))
