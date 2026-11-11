from collections import Counter
from random import Random
import unittest

from contact_lattice import ContactLattice, contact_row
from contact_product_lattice_audit import lattice_contains
from odd_cycle_wave_contacts import OddCycleWaveContacts
from scalar_counter import _advance


class OddCycleWaveTests(unittest.TestCase):
    def test_complete_scalar_cycles_and_integer_indices(self):
        for axes in ((2, 5, 11), (2, 5, 17)):
            form = OddCycleWaveContacts((axes,))
            current = list(form.state_at())
            start, seen = tuple(current), set()
            lattice = ContactLattice(form.rank)
            for time in range(form.period):
                self.assertNotIn(tuple(current), seen)
                seen.add(tuple(current))
                self.assertEqual(current[-1], 0)
                self.assertLessEqual(max(current), 4)
                actual, offset, heads = contact_row(current), 0, []
                for edge in form.groups[0]:
                    for _ in range(edge.heads):
                        block = (actual >> offset) & ((1 << edge.width) - 1)
                        self.assertIn(block, (1 << (edge.width - 1), (1 << (edge.width - 1)) | 1))
                        heads.append(block & 1)
                        offset += edge.width
                self.assertEqual((tuple(heads),), form.reduced_row(time))
                lattice.add((1 << len(heads)) | sum(value << i for i, value in enumerate(heads)))
                _advance(current)
            self.assertEqual(tuple(current), start)
            self.assertEqual((lattice.rank, lattice.index), (form.rank, 2))

    def test_exact_signed_membership_and_ambient_constraints(self):
        form = OddCycleWaveContacts(((2, 5, 11),))
        lattice = ContactLattice(form.rank)
        for time in range(form.period):
            row = form.reduced_row(time)[0] + (1,)
            lattice.add(sum(value << i for i, value in enumerate(row)))
        rng = Random(110)
        for _ in range(200):
            vector = [rng.randrange(-10, 11) for _ in range(form.rank)]
            self.assertEqual(form.contains_reduced((vector[:-1],), vector[-1]),
                             lattice_contains(vector, lattice.basis, Counter()))
        for index in range(form.head_counts[0]):
            self.assertFalse(form.contains_sparse(((0, index, 1),)))
            self.assertTrue(form.contains_sparse(((0, index, 2),)))
        row = [form.contact_coordinate(cut, 73) for cut in range(1, form.width + 1)]
        self.assertTrue(form.contains(row))
        for index in (0, 1, form.groups[0][0].width - 1):
            bad = row.copy()
            bad[index] += 1
            self.assertFalse(form.contains(bad))

    def test_sparse_physical_torsion_certificates(self):
        for cycles in (((2, 5, 11),), ((2, 5, 11, 17, 23),), ((2, 5, 11), (17, 23, 29))):
            form = OddCycleWaveContacts(cycles)
            self.assertEqual(form.torsion_order, 2 ** len(cycles))
            for group, size in enumerate(form.head_counts):
                indices = range(size) if form.period == 110 else (0, size // 2, size - 1)
                for index in indices:
                    coefficients = form.torsion_witness(group, index)
                    self.assertLessEqual(len(coefficients), 15)
                    self.assertEqual(sum(coefficients.values()), 0)
                    combined = [[0] * count for count in form.head_counts]
                    for time, coefficient in coefficients.items():
                        for i, word in enumerate(form.reduced_row(time)):
                            combined[i] = [a + coefficient * b for a, b in zip(combined[i], word)]
                    expected = [[0] * count for count in form.head_counts]
                    expected[group][index] = 2
                    self.assertEqual(combined, expected)

    def test_huge_symbolic_construction(self):
        axis = 3 * 10**100 - 1
        form = OddCycleWaveContacts(((2, 5, axis),))
        self.assertEqual(form.period, 10 * axis)
        self.assertEqual(form.head_counts, (5 * axis + 2,))
        self.assertEqual(form.torsion_order, 2)
        self.assertTrue(form.contains_sparse(((0, 0, 3), (0, 0, -1)), endpoint=-9))
        coefficients = form.torsion_witness(0, 0)
        self.assertEqual(sum(value * form.contact_coordinate(1, time)
                             for time, value in coefficients.items()), 2)
        for cut in (2, 6, 7, form.width - 1, form.width):
            self.assertEqual(sum(value * form.contact_coordinate(cut, time)
                                 for time, value in coefficients.items()), 0)
        self.assertLess(form.work['selected_operations'], 1000)
        for method in (form.state_at, form.reduced_row):
            with self.assertRaises(RuntimeError):
                method()

    def test_validation_and_caps(self):
        for cycles in ((), ((2, 5),), ((2, 5, 11, 17),), ((2, 5, 5),),
                       ((2, 5, 7),), ((True, 5, 11),), ((2, 5, 11), (17, 23, 5))):
            with self.assertRaises(ValueError):
                OddCycleWaveContacts(cycles)
        for options in (dict(operation_cap=0), dict(record_cap=0)):
            with self.assertRaises(RuntimeError):
                OddCycleWaveContacts(((2, 5, 11),), **options)
        form = OddCycleWaveContacts(((2, 5, 11),))
        with self.assertRaises(ValueError):
            form.contains_reduced(((0,),), 0)
        with self.assertRaises(ValueError):
            form.contains_sparse(((0, 57, 2),))
        with self.assertRaises(ValueError):
            form.torsion_witness(1, 0)
        with self.assertRaises(RuntimeError):
            form.state_at(coordinate_cap=1)
        with self.assertRaises(RuntimeError):
            form.reduced_row(coordinate_cap=1)


if __name__ == '__main__':
    unittest.main()
