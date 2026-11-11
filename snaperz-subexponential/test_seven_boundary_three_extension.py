import unittest

from seven_boundary_corner_audit import reference_count
from seven_boundary_corner_counter import compile_profile, count, profile
from seven_boundary_numeric import first_return
from seven_boundary_three_extension_audit import ordinary_transfer
from seven_boundary_three_transfer import transfer, verify_certificate


class ThreeExtensionTests(unittest.TestCase):
    def test_unbounded_certificate(self):
        proof = verify_certificate(c_lower=0)
        self.assertEqual((proof['final_boxes'], proof['symbolic_pre_states']), (18, 94))
        for c in (6, 10):
            for residue in range(12):
                self.assertIsNone(compile_profile(profile((24+residue, 3, c)), 0).unfinished)

    def test_ordinary_low_C_transfers(self):
        for c in range(12):
            for a in (10, 11, 12, 23):
                answer = transfer(7, a, c, c_lower=0)
                self.assertEqual(answer, ordinary_transfer(7, a, c, answer['head_one_returns']))

    def test_new_complete_periods(self):
        for point, period in (((19, 3, 30), 18576), ((21, 7, 24), 28028)):
            self.assertEqual(count(*point)['event'], 'exit')
            answer = count(*point, three_lower=0)
            self.assertEqual(answer['event'], 'cycle')
            self.assertEqual(answer['elapsed'], period)
            self.assertEqual(answer, reference_count(point, ordinary=True, three_lower=0))

    def test_binary_native_returns(self):
        for c in (6, 10):
            point = (24+12*2**1000, 3, c)
            proof = compile_profile(profile(point), 0)
            original = (1, point[0], 1, point[1], point[2], 1)
            matches = [piece for piece in proof.pieces
                       if all(low <= x and (high is None or x <= high)
                              for x, (low, high) in zip(original, piece.box))]
            self.assertEqual(len(matches), 1)
            self.assertEqual(matches[0].apply(original), first_return(*point, thin_lower=2, three_lower=0))

    def test_guards_and_remaining_stops(self):
        for lower in (-1, 1, True, 0.0):
            with self.assertRaises(ValueError):
                transfer(7, 10, 0, c_lower=lower)
            with self.assertRaises(ValueError):
                count(100, 12, 12, three_lower=lower)
            with self.assertRaises(ValueError):
                compile_profile(profile((100, 12, 12)), lower)
        with self.assertRaises(ValueError):
            transfer(7, 10, -1, c_lower=0)
        for point in ((100, 2, 1), (100, 2, 4)):
            answer = count(*point, three_lower=0)
            self.assertEqual(answer['event'], 'exit')
            self.assertEqual(answer['elapsed'], 0)


if __name__ == '__main__':
    unittest.main()
