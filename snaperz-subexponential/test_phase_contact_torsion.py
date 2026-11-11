from collections import Counter
from itertools import product
import unittest

from contact_lattice import ContactLattice, contact_row
from contact_product_lattice import determinant
from local_score_obstruction import sector
from phase_contact_torsion import construct
from scalar_counter import _advance


def in_basis(vector, lattice):
    row = list(vector)
    for k, pivot in sorted(lattice.basis.items()):
        q, r = divmod(row[k], pivot[k])
        if r:
            return False
        row = [a - q * b for a, b in zip(row, pivot)]
    return not any(row)


class PhaseContactTorsionTests(unittest.TestCase):
    def test_circulant_congruences_and_exact_index(self):
        for period in (16, 18, 20):
            form = construct(period)
            matrix = form.head_matrix()
            self.assertEqual(abs(determinant(matrix)), form.torsion_order)
            lattice = ContactLattice(form.phase_blocks)
            for row in matrix:
                self.assertTrue(form.reduced_contains(row, 0))
                lattice.add(sum(a << j for j, a in enumerate(row)))
            self.assertEqual(lattice.index, form.torsion_order)
            # Every binary vector, plus negative and larger coordinates,
            # compares the formula with independent Euclidean membership.
            for row in product((0, 1), repeat=form.phase_blocks):
                self.assertEqual(form.reduced_contains(row, -7), in_basis(row, lattice))
            for a in range(-10, 11):
                row = (a,) + (0,) * (form.phase_blocks - 1)
                self.assertEqual(form.reduced_contains(row, 23), in_basis(row, lattice))
                self.assertEqual(in_basis(row, lattice), a % form.torsion_order == 0)

    def test_full_products_and_repeated_columns(self):
        for period in (16, 18, 20):
            for repeats in (0, 1, 4):
                form = construct(period, repeats)
                source = current = form.state_at()
                for t in range(period):
                    self.assertEqual(tuple(current), form.state_at(t))
                    self.assertEqual(sector(current), t % 2)
                    mask = contact_row(current)
                    for j in range(form.phase_blocks + repeats):
                        start = j * form.block_width
                        expected = (1 << (form.block_width - 1)) | int(current[start] == 1)
                        self.assertEqual((mask >> start) & ((1 << form.block_width) - 1), expected)
                    current = list(current)
                    _advance(current)
                    self.assertEqual(tuple(current) == source, t == period - 1)
                self.assertEqual(form.rank + form.free_rank, form.width)

    def test_symbolic_width_and_caps(self):
        for period in (16, 18, 20):
            form = construct(period, 10**100)
            self.assertEqual(form.construction['component_sweeps'], period)
            for time in (0, 1, 10**100 + 31, -1):
                for i in (0, form.block_width, form.width - 2, form.width - 1):
                    j, k = divmod(i, form.block_width)
                    phase = 2 * j if j < form.phase_blocks else 0
                    self.assertEqual(form.coordinate(i, time), form.cycle[(time + phase) % period][k])
            with self.assertRaises(RuntimeError):
                form.state_at()
            with self.assertRaises(RuntimeError):
                construct(period, sweep_cap=period - 1)
        with self.assertRaises(ValueError):
            construct(12)
        with self.assertRaises(ValueError):
            construct(16, -1)


if __name__ == '__main__':
    unittest.main()
