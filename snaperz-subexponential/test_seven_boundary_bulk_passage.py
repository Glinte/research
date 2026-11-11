from collections import Counter
import unittest

from seven_boundary_bulk import controllers
from seven_boundary_bulk_passage import passage
from seven_boundary_bulk_passage_audit import binary_periodic_control, old_drift_control, ordinary_passage


class BulkPassageTests(unittest.TestCase):
    def test_first_event_on_every_residue_at_guard_edges(self):
        for residues in controllers():
            point = tuple(64+r for r in residues)
            self.assertEqual(passage(*point), ordinary_passage(*point))

    def test_drift_and_periodic_passages_from_interior(self):
        for residues in controllers():
            point = tuple(96+r+4*i for i, r in enumerate(residues))
            work = Counter()
            self.assertEqual(passage(*point, work), ordinary_passage(*point))
            self.assertLessEqual(work['explicit_boundary_returns'], 12)

    def test_primitive_return_can_precede_controller_closure(self):
        self.assertEqual(passage(64, 68, 65)['boundary_returns'], 1)
        self.assertEqual(passage(100, 92, 96)['boundary_returns'], 2)
        for point in ((64, 68, 65), (100, 92, 96)):
            self.assertEqual(passage(*point), ordinary_passage(*point))

    def test_binary_mass_controls(self):
        for residues, program in controllers().items():
            point = tuple(128+r+4*(i+1)*2**1000 for i, r in enumerate(residues))
            work = Counter()
            result = passage(*point, work)
            self.assertLessEqual(work['explicit_boundary_returns'], 12)
            if not any(program.shift):
                self.assertEqual(result, binary_periodic_control(point))
            if residues[0] == 2:
                self.assertEqual(result, old_drift_control(point))

    def test_full_guard_includes_intermediate_states(self):
        # A controller endpoint alone cannot validate a whole repeated lap.
        found = False
        for residues, program in controllers().items():
            point = tuple(64+r for r in residues)
            if not any(program.shift) and any(x < g for x, g in zip(point, program.guard)):
                found = True
                result = passage(*point)
                self.assertEqual(result['event'], 'exit')
                self.assertEqual(result, ordinary_passage(*point))
        self.assertTrue(found)

    def test_invalid_inputs(self):
        for point in ((63, 64, 64), (64, False, 64), (64, 64, 1.5)):
            with self.assertRaises(ValueError):
                passage(*point)


if __name__ == '__main__':
    unittest.main()
