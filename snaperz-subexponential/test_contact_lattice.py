"""Independent arithmetic and dynamical checks for the contact detour."""

from itertools import combinations
from math import gcd
from random import Random
import unittest

from contact_lattice import ContactLattice, contact_row, prime_contact_minor
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep


def determinant(matrix):
    """Small independent Leibniz expansion, used only in tests."""
    if not matrix:
        return 1
    return sum((-1) ** j * value * determinant(
        [row[:j] + row[j+1:] for row in matrix[1:]])
        for j, value in enumerate(matrix[0]))


class ContactLatticeTests(unittest.TestCase):
    def test_integer_index_against_all_maximal_minors(self):
        for n in range(1, 4):
            for count in range(1, 5):
                for masks in combinations(range(1 << n), count):
                    lattice = ContactLattice(n)
                    for mask in masks:
                        lattice.add(mask)
                    divisor = 0
                    for subset in combinations(masks, n):
                        matrix = [[(mask >> k) & 1 for k in range(n)]
                                  for mask in subset]
                        divisor = gcd(divisor, determinant(matrix))
                    self.assertEqual(lattice.index, divisor or None)
        lattice = ContactLattice(3)
        for mask in (3, 5, 6):
            lattice.add(mask)
        self.assertEqual(lattice.index, 2)
        self.assertFalse(lattice.is_full_integer_lattice)
        lattice.add(1)
        self.assertEqual(lattice.index, 1)

    def test_normalized_basis_and_integer_membership(self):
        random = Random(17)
        for width in (5, 12, 35, 69):
            lattice = ContactLattice(width)
            masks = [random.randrange(1 << width) for _ in range(2 * width)]
            for mask in masks:
                lattice.add(mask)
                for k, pivot in lattice.basis.items():
                    self.assertGreater(pivot[k], 0)
                    self.assertTrue(all(value == 0 for value in pivot[:k]))
                    for j, row in lattice.basis.items():
                        if j < k:
                            self.assertTrue(0 <= row[k] < pivot[k])
            # Every inserted vector belongs to the final integer lattice;
            # division by a pivot must be exact when eliminating its entry.
            for mask in masks:
                row = [(mask >> k) & 1 for k in range(width)]
                for k, pivot in sorted(lattice.basis.items()):
                    self.assertEqual(row[k] % pivot[k], 0)
                    quotient = row[k] // pivot[k]
                    row = [a - quotient * b for a, b in zip(row, pivot)]
                self.assertFalse(any(row))

    def test_small_complete_domains(self):
        classifier = ErasureClassifier()
        for n in range(1, 9):
            seen = set()
            for source in states(n):
                if source in seen:
                    continue
                cycle = []
                current = source
                while not cycle or current != source:
                    cycle.append(current)
                    seen.add(current)
                    current = sweep(current)
                lattice = ContactLattice(n)
                all_contacts = 0
                largest = []
                for state in cycle:
                    row = contact_row(state)
                    lattice.add(row)
                    all_contacts |= row
                    largest.append((row & ((1 << (n - 1)) - 1)).bit_length())
                self.assertTrue(all(largest[(t + 1) % len(cycle)] >= b - 1
                                    for t, b in enumerate(largest)))
                erodible = classifier.classify(source)[0] == 0
                self.assertEqual(all_contacts == (1 << n) - 1, erodible)
                self.assertEqual(lattice.is_full_integer_lattice, erodible)
                certificate = prime_contact_minor(cycle)
                expected = erodible and 0 in largest
                self.assertEqual(certificate['status'] == 'certified', expected)
                if expected:
                    for j, mask in enumerate(certificate['row_masks']):
                        proper = mask & ((1 << (n - 1)) - 1)
                        self.assertEqual(proper.bit_length(), j)
                    if n <= 6:
                        matrix = [[(mask >> k) & 1 for k in range(n)]
                                  for mask in certificate['row_masks']]
                        self.assertEqual(determinant(matrix),
                                         certificate['determinant'])

    def test_erodible_cycle_without_a_prime(self):
        source = (1, 1, 2, 0, 1)
        cycle = [source]
        while sweep(cycle[-1]) != source:
            cycle.append(sweep(cycle[-1]))
        self.assertEqual(len(cycle), 5)
        self.assertEqual(prime_contact_minor(cycle)['status'], 'inapplicable')
        matrix = [[(contact_row(x) >> k) & 1 for k in range(5)] for x in cycle]
        self.assertEqual(abs(determinant(matrix)), 1)

    def test_validation(self):
        for width in (0, -1, True, 1.0):
            with self.assertRaises(ValueError):
                ContactLattice(width)
        lattice = ContactLattice(3)
        for mask in (-1, 8, True, 1.0):
            with self.assertRaises(ValueError):
                lattice.add(mask)
        with self.assertRaises(ValueError):
            prime_contact_minor([])
        with self.assertRaises(ValueError):
            prime_contact_minor([(1,), (1, 1)])


if __name__ == '__main__':
    unittest.main()
