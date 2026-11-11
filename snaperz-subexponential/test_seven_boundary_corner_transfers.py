import unittest

from seven_boundary_corner_audit import reference_count
from seven_boundary_corner_counter import compile_profile, count, profile
from seven_boundary_corner_transfers import four_unit_transfer, six_unit_transfer, front_transfer, verify_certificates
from seven_boundary_corner_transfers_audit import OPTIONS, ordinary_passage


class CornerTransferTests(unittest.TestCase):
    def test_unbounded_certificates(self):
        proofs = verify_certificates()
        self.assertEqual(len(proofs), 7)
        self.assertEqual(sum(proof['symbolic_pre_states'] for proof in proofs), 192)
        for c in (1, 4):
            for residue in range(36):
                self.assertIsNone(compile_profile(profile((36+residue, 2, c), modulus=36), 0, True).unfinished)

    def test_ordinary_summed_passages(self):
        for a in (2, 3):
            for d in range(4, 21):
                answer = four_unit_transfer(2, a, d)
                self.assertEqual(answer, ordinary_passage((1, 1, 2, 1, a, 1, d), answer['head_one_returns']))
        for u in range(9, 25):
            answer = six_unit_transfer(u, 3)
            self.assertEqual(answer, ordinary_passage((1, 1, u, 3, 3, 1, 0), answer['head_one_returns']))
        for kind in (1, 2):
            for d in range(13, 31):
                answer = front_transfer(9, d, kind)
                self.assertEqual(answer, ordinary_passage((1, 9, 0, kind, 3, 1, d), answer['head_one_returns']))

    def test_new_complete_periods(self):
        for point, period in (((100, 2, 1), 17316), ((100, 2, 4), 44930), ((25, 2, 4), 19974)):
            self.assertEqual(count(*point, three_lower=0)['event'], 'exit')
            answer = count(*point, **OPTIONS)
            self.assertEqual(answer['event'], 'cycle')
            self.assertEqual(answer['elapsed'], period)
            self.assertEqual(answer, reference_count(point, ordinary=True, **OPTIONS))

    def test_binary_complete_Q_replay(self):
        for c in (1, 4):
            point = (100+360*2**200, 2, c)
            answer = count(*point, **OPTIONS)
            self.assertEqual(answer['event'], 'cycle')
            self.assertEqual(answer, reference_count(point, **OPTIONS))
            self.assertGreater(answer['elapsed'].bit_length(), 400)

    def test_guards(self):
        for args in ((1, 2, 4), (2, 4, 4), (2, 2, 3), (True, 2, 4)):
            with self.assertRaises(ValueError):
                four_unit_transfer(*args)
        for args in ((8, 3), (9, 2), (9, True)):
            with self.assertRaises(ValueError):
                six_unit_transfer(*args)
        for flag in (0, 1, None):
            with self.assertRaises(ValueError):
                count(100, 2, 4, extra_transfers=flag)
        for args in ((8, 13, 1), (9, 12, 1), (9, 9, 2), (9, 13, True)):
            with self.assertRaises(ValueError):
                front_transfer(*args)


if __name__ == '__main__':
    unittest.main()
