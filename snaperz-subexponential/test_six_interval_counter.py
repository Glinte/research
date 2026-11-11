from collections import Counter
from math import gcd
import unittest

from six_cell_returns import first_return
from six_interval_counter import SectionModel, count_orbit
from snaperz import sweep
from test_family_reversal import compositions


class SixIntervalCounterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = {}

    @classmethod
    def model(cls, mass):
        if mass not in cls.models:
            cls.models[mass] = SectionModel(mass)
        return cls.models[mass]

    def compare_return(self, model, rank):
        state = model.unrank(rank)
        self.assertEqual(model.rank(state), rank)
        expected, actual = first_return(state), model.return_at(rank)
        self.assertEqual(actual, {name: expected[name] for name in actual})

    def test_complete_small_interval_maps(self):
        for mass in list(range(1, 13)) + [24, 31]:
            model = self.model(mass)
            for rank in range(1, model.size + 1):
                self.compare_return(model, rank)

    def test_complete_small_ordinary_cycles(self):
        for mass in range(11):
            model = self.model(mass) if mass else None
            unseen = set(compositions(6, mass))
            for source in compositions(6, mass):
                if source not in unseen:
                    continue
                current, period, visits = source, 0, 0
                while period == 0 or current != source:
                    unseen.remove(current)
                    visits += current[-1] == 1
                    period += 1
                    current = sweep(current)
                result = count_orbit(source, model=model)
                self.assertEqual((result['period'], result['terminal_visits']), (period, visits))

    def test_huge_compiler_piece_boundaries(self):
        model = self.model(2**1000 + 25)
        self.assertGreater(model.size.bit_length(), 1000)
        self.assertLess(len(model.pieces), 30000)
        self.assertLessEqual(model.work['maximum_explicit_returns'], 13)
        for piece in model.pieces:
            for rank in sorted({piece.lo, (piece.lo + piece.hi) // 2, piece.hi}):
                self.compare_return(model, rank)

    def test_unbounded_section_orbit_and_independent_long_cycle(self):
        mass = 2**1000 + 25
        model, work = self.model(mass), Counter()
        source = (1, 1, 1, 0, 1, mass - 4)
        result = count_orbit(source, work, model=model)
        pair_mass = mass - 3
        divisor = gcd(5, pair_mass)
        self.assertEqual((result['period'], result['terminal_visits'], result['section_returns']),
                         (5 * pair_mass // divisor, 5 // divisor, 2 * pair_mass // divisor))
        self.assertGreater(result['section_returns'].bit_length(), 1000)
        self.assertLess(work['rounds'], 1000)
        source = (1, 2, 1, 2, 1, 33)
        current, period, visits = source, 0, 0
        while period == 0 or current != source:
            visits += current[-1] == 1
            period += 1
            current = sweep(current)
            self.assertLess(period, 10000)
        result = count_orbit(source, model=self.model(40))
        self.assertEqual((result['period'], result['terminal_visits']), (period, visits))

    def test_validation_and_explicit_compilation_cap(self):
        with self.assertRaises(RuntimeError):
            SectionModel(12, max_pieces=5)
        for mass in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                SectionModel(mass)
        with self.assertRaises(ValueError):
            count_orbit((5, 0, 0, 0, 0, 0), model=self.model(8))
        with self.assertRaises(ValueError):
            self.model(8).rank((8, 0, 0, 0, 0))
        for rank in (0, self.model(8).size + 1, True):
            with self.assertRaises(ValueError):
                self.model(8).unrank(rank)


if __name__ == '__main__':
    unittest.main()
