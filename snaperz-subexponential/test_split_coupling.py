import unittest

from split_coupling_audit import coupling_controls, sector_controls, sections
from snaperz import sweep


class SplitCouplingTests(unittest.TestCase):
    def test_whole_alternating_sector(self):
        rows = sector_controls()
        self.assertEqual(sum(r['sector_states'] for r in rows), 4110)
        self.assertTrue(all(r['head_one_states'] == r['second_zero_states'] for r in rows))

    def test_two_returns_and_independent_physical_clock(self):
        rows = coupling_controls()
        self.assertEqual(sum(r['reduced_states'] for r in rows), 2055)
        self.assertGreater(sum(r['nonzero_parity_boundary_corrections'] for r in rows), 0)

    def test_smallest_section_and_root_phase(self):
        self.assertEqual(sections((1,)), ((2, 0), (1, 2, 0), (3, 0, 0)))
        for m in range(1, 30):
            root = (m,) + (0,) * (m - 1)
            _, c, q = sections(root)
            self.assertEqual(q, (m + 2,) + (0,) * (m + 1))
            self.assertEqual(sweep(c), q)


if __name__ == '__main__':
    unittest.main()
