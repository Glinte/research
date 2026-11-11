from collections import Counter
from itertools import combinations
from math import gcd
from random import Random
import unittest

from contact_lattice import ContactLattice, contact_row
from contact_product_lattice_audit import lattice_contains
from scalar_counter import _advance
from wave_contact_marginals import CompletePhaseWaves, invert_three_filter


def flatten(heads, endpoint):
    return tuple(value for word in heads for value in word) + (endpoint,)


def unflatten(vector, periods):
    offset, groups = 0, []
    for period in periods:
        groups.append(vector[offset:offset + period])
        offset += period
    return groups, vector[-1]


class WaveMarginalTests(unittest.TestCase):
    def test_integer_filter_inverse(self):
        rng = Random(61)
        for period in range(1, 70):
            if period % 3 == 0:
                continue
            for _ in range(15):
                values = [rng.randrange(-20, 21) for _ in range(period - 1)]
                values.append(-sum(values))
                inverse = invert_three_filter(values)
                self.assertEqual(sum(inverse), 0)
                self.assertEqual(tuple(inverse[t] + inverse[(t - 1) % period] + inverse[(t - 2) % period]
                                       for t in range(period)), tuple(values))
        for values in ((), (1,), (0, 0, 0), (False,)):
            with self.assertRaises(ValueError):
                invert_three_filter(values)

    def test_full_physical_cycles_and_integer_membership(self):
        rng = Random(71)
        for widths in ((5,), (6,), (6, 8), (5, 12), (6, 10, 21), (5, 5)):
            form = CompletePhaseWaves(widths)
            current = list(form.state_at())
            root, rows = tuple(current), []
            lattice = ContactLattice(sum(form.periods) + 1)
            for time in range(form.period):
                actual = contact_row(current)
                offset, groups = 0, []
                for width, period in zip(form.widths, form.periods):
                    group = []
                    for _ in range(period):
                        group.append((actual >> offset) & 1)
                        self.assertEqual((actual >> (offset + width - 1)) & 1, 1)
                        self.assertEqual((actual >> (offset + 1)) & ((1 << (width - 2)) - 1), 0)
                        offset += width
                    groups.append(tuple(group))
                self.assertEqual(tuple(groups), form.reduced_row(time))
                row = flatten(groups, 1)
                rows.append(row)
                lattice.add(sum(value << j for j, value in enumerate(row)))
                _advance(current)
            self.assertEqual(tuple(current), root)
            self.assertEqual(lattice.rank, form.rank)
            for _ in range(40):
                vector = [0] * (sum(form.periods) + 1)
                for _ in range(5):
                    row, coefficient = rng.choice(rows), rng.randrange(-3, 4)
                    vector = [a + coefficient * b for a, b in zip(vector, row)]
                for perturb in (False, True):
                    candidate = vector.copy()
                    if perturb:
                        candidate[rng.randrange(len(candidate))] += 1
                    groups, endpoint = unflatten(candidate, form.periods)
                    self.assertEqual(form.contains_reduced(groups, endpoint),
                                     lattice_contains(candidate, lattice.basis, Counter()))

    def test_rank_union_with_repeated_and_overlapping_periods(self):
        for count in range(1, 6):
            widths = (5, 6, 8, 10, 21)[:count]
            form = CompletePhaseWaves(widths)
            expected = sum((-1) ** (size + 1) * gcd(*part)
                           for size in range(1, count + 1)
                           for part in combinations(form.periods, size))
            self.assertEqual(form.rank, expected)
        self.assertEqual(CompletePhaseWaves((6, 6, 6)).rank, 10)
        self.assertEqual(CompletePhaseWaves((6, 10, 21)).rank, 70)

    def test_ambient_constraints_and_symbolic_coordinates(self):
        form = CompletePhaseWaves((5, 12))
        row = [form.contact_coordinate(cut, 100) for cut in range(1, form.width + 1)]
        self.assertTrue(form.contains(row))
        row[1] = 1
        self.assertFalse(form.contains(row))
        width = 10**50 + 5
        form = CompletePhaseWaves((width, width + 1))
        p, q = form.periods
        self.assertEqual(form.rank, p + q - gcd(p, q))
        phase, time = p - 3, 10**100 + 7
        self.assertEqual(form.contact_coordinate(phase * width + 1, time),
                         int((time + phase) % p % 3 == 2))
        self.assertEqual(form.contact_coordinate(phase * width + width, time), 1)
        with self.assertRaises(RuntimeError):
            form.state_at()
        with self.assertRaises(RuntimeError):
            form.reduced_row()

    def test_caps_and_input_validation(self):
        for kwargs in (dict(operation_cap=0), dict(record_cap=0)):
            with self.assertRaises(RuntimeError):
                CompletePhaseWaves((5, 6), **kwargs)
        for widths in ((), (4,), (True,)):
            with self.assertRaises(ValueError):
                CompletePhaseWaves(widths)
        form = CompletePhaseWaves((5,))
        with self.assertRaises(ValueError):
            form.contains_reduced(((1,),), 1)
        with self.assertRaises(ValueError):
            form.contact_coordinate(0)
        with self.assertRaises(ValueError):
            form.state_at(0.5)


if __name__ == '__main__':
    unittest.main()
