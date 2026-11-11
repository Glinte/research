import unittest

from seven_boundary_bulk import first_return as bulk_return
from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_faces import compiled_rules, first_return
from seven_boundary_numeric import first_return as numeric_return


class BoundaryFaceTests(unittest.TestCase):
    def test_complete_unbounded_faces(self):
        groups, work, families = compiled_rules()
        self.assertEqual(len(groups), 576)
        self.assertEqual(work['rules'], 956)
        self.assertEqual(work['symbolic_pre_states'], 69684)
        self.assertEqual(work['maximum_operations'], 1805)
        self.assertEqual(work['maximum_clock_degree'], 3)
        self.assertEqual(len(families), 7)

    def test_ordinary_sources_with_every_small_parameter(self):
        for position in range(3):
            for small in range(1 if position == 0 else 0, 64):
                point = [64, 68, 72]
                point[position] = small
                self.assertEqual(first_return(*point), ordinary_return(*point))

    def test_all_pieces_have_binary_controls(self):
        for pieces in compiled_rules()[0].values():
            for piece in pieces:
                original = tuple(low+piece.modulus*2**1000 if high is None else low
                                 for low, high in piece.box)
                point = tuple(original[i] for i in (1, 3, 4))
                self.assertEqual(piece.apply(original), numeric_return(*point))
                self.assertEqual(first_return(*point), piece.apply(original))

    def test_three_large_dispatch(self):
        for point in ((64, 64, 64), (65, 66, 67), (2**1000, 2**1000+1, 2**1000+2)):
            self.assertEqual(first_return(*point), bulk_return(*point))

    def test_domain_rejection(self):
        for point in ((0, 100, 100), (63, 63, 100), (100, -1, 100), (100, True, 100)):
            with self.assertRaises(ValueError):
                first_return(*point)


if __name__ == '__main__':
    unittest.main()
