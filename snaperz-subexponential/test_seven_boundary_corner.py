import unittest

from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_corner_audit import reference_count
from seven_boundary_corner_counter import compile_profile, count, profile
from seven_boundary_interval import FIELDS


class CornerCounterTests(unittest.TestCase):
    def test_native_unbounded_profile(self):
        point = (100, 12, 12)
        proof = compile_profile(profile(point))
        self.assertIsNone(proof.unfinished)
        self.assertIs(proof, compile_profile(profile((100+12*2**200, 12, 12))))
        for piece in proof.pieces:
            original = tuple(low for low, _ in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            self.assertEqual(piece.apply(original), ordinary_return(*point))

    def test_ordinary_cycles_and_stopped_passages(self):
        for point in ((1, 1, 1), (100, 12, 12), (18, 2, 20), (18, 18, 18),
                      (19, 3, 30), (21, 7, 24)):
            self.assertEqual(count(*point), reference_count(point, ordinary=True))

    def test_long_cycle_and_entrance(self):
        answer = count(9972, 12, 12)
        self.assertEqual(answer['event'], 'cycle')
        self.assertEqual(answer['elapsed'], 425027303144)
        self.assertEqual(answer['terminal_visits'], 212377550)
        other = count(5001, 3, 4992)
        self.assertEqual(other['event'], 'cycle')
        self.assertEqual([answer[field] for field in FIELDS], [other[field] for field in FIELDS])
        self.assertEqual(other['endpoint'], (1, 1, 5001, 1, 3, 4992, 1))

    def test_binary_corner_cycle(self):
        answer = count(9972+120*2**200, 12, 12)
        other = count(5001+60*2**200, 3, 4992+60*2**200)
        self.assertEqual(answer['event'], 'cycle')
        self.assertEqual([answer[field] for field in FIELDS], [other[field] for field in FIELDS])
        self.assertGreater(answer['elapsed'].bit_length(), 600)

    def test_failed_construction_is_an_explicit_stop(self):
        point = (100, 2, 1)
        proof = compile_profile(profile(point))
        self.assertIsNotNone(proof.unfinished)
        self.assertFalse(proof.pieces)
        answer = count(*point)
        self.assertEqual(answer['event'], 'exit')
        self.assertTrue(all(answer[field] == 0 for field in FIELDS))
        later = count(19, 3, 30)
        self.assertEqual(later['event'], 'exit')
        self.assertEqual(later['elapsed'], 8336)
        self.assertEqual(later['endpoint'], (1, 1, 43, 1, 3, 6, 1))

    def test_invalid_input(self):
        for point in ((0, 1, 1), (-1, 2, 3), (1, -1, 3), (True, 1, 1), (1, 1.0, 1)):
            with self.assertRaises(ValueError):
                count(*point)
        with self.assertRaises(ValueError):
            profile((18, 18, 2))


if __name__ == '__main__':
    unittest.main()
