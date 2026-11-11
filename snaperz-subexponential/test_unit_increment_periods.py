import unittest
from itertools import product

from unit_increment_periods import (box_states, cycles, lattice_certificate,
                                   necessary_dimension, prime_powers,
                                   small_unit_maps, unit_increment_violation)


class UnitIncrementPeriodTests(unittest.TestCase):
    def test_exhaustive_small_boxes_and_lattice_structure(self):
        for bounds, expected in (((3,), 20), ((1, 1), 24),
                                 ((2, 2), 1573), ((1, 1, 1), 686)):
            number = 0
            for mapping in small_unit_maps(bounds):
                record = lattice_certificate(bounds, mapping)
                self.assertTrue(all(record['lcm_bound'] % p == 0 for p in record['periods']))
                number += 1
            self.assertEqual(number, expected)

    def test_enumerator_against_unfiltered_maps(self):
        bounds = (1, 1)
        domain = box_states(bounds)
        brute = {tuple(values) for values in product(domain, repeat=len(domain))
                 if unit_increment_violation(bounds, dict(zip(domain, values))) is None}
        generated = {tuple(mapping[x] for x in domain) for mapping in small_unit_maps(bounds)}
        self.assertEqual(generated, brute)

    def test_coordinate_rotations_and_independent_factors(self):
        bounds = (1,)*5
        mapping = {x: (x[1], x[0], x[3], x[4], x[2]) for x in box_states(bounds)}
        certificate = lattice_certificate(bounds, mapping)
        self.assertIn(6, certificate['periods'])
        self.assertEqual(certificate['irreducible_periods'], [2, 3])
        self.assertEqual(certificate['lattice_action_order'], 6)
        self.assertEqual(necessary_dimension(6), 3)  # Necessary, not sufficient.

    def test_monotonicity_alone_does_not_give_the_bound(self):
        bounds = (1,)*4
        states = box_states(bounds)
        middle = [x for x in states if sum(x) == 2]
        ring = middle[:5]
        mapping = {x: ((0,)*4 if sum(x) < 2 else (1,)*4 if sum(x) > 2 else x)
                   for x in states}
        mapping.update({x: ring[(i+1) % 5] for i, x in enumerate(ring)})
        for x in states:
            for y in states:
                if all(a <= b for a, b in zip(x, y)):
                    self.assertTrue(all(a <= b for a, b in zip(mapping[x], mapping[y])))
        self.assertIn(5, [len(c) for c in cycles(mapping)])
        self.assertIsNotNone(unit_increment_violation(bounds, mapping))

    def test_nonexpansiveness_alone_does_not_give_the_bound(self):
        mapping = {(i,): (2-i,) for i in range(3)}
        self.assertIn(2, [len(c) for c in cycles(mapping)])
        self.assertIsNotNone(unit_increment_violation((2,), mapping))
        for x in mapping:
            for y in mapping:
                self.assertEqual(abs(x[0]-y[0]), abs(mapping[x][0]-mapping[y][0]))

    def test_finite_horizon_clock_is_outside_recurrent_claim(self):
        horizon = 20
        mapping = {(i,): (min(i+1, horizon),) for i in range(horizon+1)}
        self.assertIsNone(unit_increment_violation((horizon,), mapping))
        self.assertEqual([len(c) for c in cycles(mapping)], [1])
        state, observations = (0,), []
        for _ in range(horizon+2):
            observations.append(int(state[0] % 5 == 0))
            state = mapping[state]
        self.assertEqual(observations[:horizon+1], [int(i % 5 == 0) for i in range(horizon+1)])
        self.assertNotEqual(observations[-1], int((horizon+1) % 5 == 0))

    def test_prime_power_arithmetic_and_invalid_inputs(self):
        self.assertEqual(prime_powers(360), ((2, 3, 8), (3, 2, 9), (5, 1, 5)))
        self.assertEqual(necessary_dimension(360), 9)
        self.assertEqual(necessary_dimension(201661), 201661)
        for value in (0, -1, True, 2.5):
            with self.assertRaises(ValueError):
                necessary_dimension(value)
        with self.assertRaises(ValueError):
            unit_increment_violation((1,), {(0,): (0,)})
        with self.assertRaises(ValueError):
            list(small_unit_maps((1,), max_maps=0))
        work = {}
        with self.assertRaises(RuntimeError):
            list(small_unit_maps((1,), work=work, max_maps=1))
        self.assertEqual(work['maps'], 1)


if __name__ == '__main__':
    unittest.main()
