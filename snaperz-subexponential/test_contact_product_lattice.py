from itertools import product
from math import lcm
from random import Random
import unittest

from bounded_three import NormalForm, TAIL_CYCLES, shield_block
from bounded_four_wave import wave_period, wave_state
from capped_erodible_catalogue import CYCLES
from contact_lattice import ContactLattice, contact_row
from contact_product_lattice import (capped_three_lattice, determinant,
                                     find_unit_minor, product_generators)
from scalar_counter import _advance
from test_contact_lattice import determinant as reference_determinant


def in_basis(vector, basis):
    vector = list(vector)
    for k, pivot in sorted(basis.items()):
        if vector[k] % pivot[k]:
            return False
        q = vector[k] // pivot[k]
        vector = [a - q * b for a, b in zip(vector, pivot)]
    return not any(vector)


class ContactProductLatticeTests(unittest.TestCase):
    def test_synchronized_generators_both_inclusions(self):
        rng = Random(811)
        for p in range(1, 13):
            for q in range(1, 13):
                left = [tuple(rng.randrange(-3, 4) for _ in range(3)) for _ in range(p)]
                right = [tuple(rng.randrange(-3, 4) for _ in range(2)) for _ in range(q)]
                result = product_generators(left, right)
                rows, g = result['rows'], result['gcd']
                self.assertEqual(len(rows), p + q - g)
                for row, witness in zip(rows, result['witnesses']):
                    rebuilt = [0] * 5
                    for t, coefficient in witness:
                        self.assertLess(t, lcm(p, q))
                        actual = left[t % p] + right[t % q]
                        rebuilt = [a + coefficient * b for a, b in zip(rebuilt, actual)]
                    self.assertEqual(tuple(rebuilt), row)
                for t in range(lcm(p, q)):
                    i, j, r = t % p, t % q, t % g
                    chosen = [rows[r]]
                    if i >= g:
                        chosen.append(rows[i])
                    if j >= g:
                        chosen.append(rows[p + j - g])
                    self.assertEqual(tuple(map(sum, zip(*chosen))), left[i] + right[j])

    def check_form(self, form):
        source = form.state_at(0)
        description = capped_three_lattice(source)
        if not source:
            self.assertEqual(description.rank, 0)
            return
        lattice = ContactLattice(len(source))
        current = list(source)
        for _ in range(form.period):
            mask = contact_row(current)
            lattice.add(mask)
            self.assertTrue(description.contains((mask >> j) & 1 for j in range(len(source))))
            _advance(current)
        self.assertEqual(tuple(current), source)
        self.assertEqual(description.rank, lattice.rank)
        for row in description.basis:
            self.assertTrue(description.contains(row))
            self.assertTrue(in_basis(row, lattice.basis))
        if description.zero_columns:
            bad = [0] * len(source)
            bad[description.zero_columns[0]] = 1
            self.assertFalse(description.contains(bad))

    def test_cap_three_exact_integer_description(self):
        blocks = [(width, phase) for width in range(4, 8) for phase in range(3)]
        for count in range(3):
            for shields in product(blocks, repeat=count):
                for width, cycle in TAIL_CYCLES.items():
                    self.check_form(NormalForm(shields, width, 0))
        for phases in product(range(3), repeat=3):
            for width in TAIL_CYCLES:
                self.check_form(NormalForm(tuple((4 + i, phase) for i, phase in enumerate(phases)),
                                           width, 0))

    def test_primitive_block_contacts_and_wide_rank_seven(self):
        for width in range(4, 101):
            for phase in range(3):
                self.assertEqual(contact_row(shield_block(width, phase)),
                                 (1 << (width - 1)) | int(phase == 1))
        form = NormalForm(((10_000, 0), (4, 1)), 5, 2)
        description = capped_three_lattice(form.state_at(0))
        self.assertEqual(description.rank, 7)
        self.assertEqual(len(description.basis), 7)
        self.check_form(form)

    def test_cap_four_unit_minors(self):
        for width, period, source, visits in CYCLES:
            current, rows = list(source), []
            for _ in range(period):
                mask = contact_row(current)
                rows.append(tuple((mask >> j) & 1 for j in range(width)))
                _advance(current)
            self.assertEqual(tuple(current), source)
            certificate = find_unit_minor(rows)
            self.assertEqual(certificate['status'], 'certified')
            selected = [rows[i] for i in certificate['row_indices']]
            self.assertEqual(determinant(selected), certificate['determinant'])
            self.assertEqual(abs(certificate['determinant']), 1)

    def test_wave_lattice_and_correlated_silent_product(self):
        for width in range(5, 41):
            current = list(wave_state(width))
            lattice = ContactLattice(width)
            observed = set()
            for _ in range(wave_period(width)):
                mask = contact_row(current)
                observed.add(mask)
                lattice.add(mask)
                _advance(current)
            self.assertEqual(tuple(current), wave_state(width))
            self.assertEqual(observed, {1 << (width - 1), (1 << (width - 1)) | 1})
            self.assertEqual(lattice.rank, 2)
        # The coprime rank formula cannot discard correlations at equal periods.
        same = capped_three_lattice(shield_block(4, 0) + shield_block(4, 0))
        shifted = capped_three_lattice(shield_block(4, 0) + shield_block(4, 1))
        self.assertEqual((same.rank, shifted.rank), (2, 3))

    def test_integer_determinants_and_inconclusive_search(self):
        rng = Random(23)
        for width in range(6):
            for _ in range(20):
                matrix = [[rng.randrange(-3, 4) for _ in range(width)] for _ in range(width)]
                self.assertEqual(determinant(matrix), reference_determinant(matrix))
        self.assertEqual(find_unit_minor(((1, 0), (0, 1)), 0)['status'], 'trial_cap')
        self.assertEqual(find_unit_minor(((2, 0), (0, 1)))['status'], 'no_unit_minor_found')
        self.assertEqual(find_unit_minor(((0, 0), (0, 0)))['status'], 'rank_deficient')
        with self.assertRaises(ValueError):
            product_generators((), ((1,),))
        with self.assertRaises(ValueError):
            capped_three_lattice((4, 0, 0, 0))
        with self.assertRaises(ValueError):
            capped_three_lattice((1,)).contains((1, 2))


if __name__ == '__main__':
    unittest.main()
