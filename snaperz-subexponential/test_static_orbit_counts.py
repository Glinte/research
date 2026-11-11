import unittest

from cut_reflection import reflection
from scalar_counter import streaming_count
from snaperz import states, sweep
from static_orbit_counts import pulse_count_from_orbit_counts, streaming_static_count


class StaticOrbitCountTests(unittest.TestCase):
    def test_parity_against_independent_midpoint_replay(self):
        for width in range(1, 36):
            actual = streaming_static_count(width)
            expected = streaming_count(width)
            for key in ('period', 'epsilon', 'pulses'):
                self.assertEqual(actual[key], expected[key])
            self.assertEqual(actual['sweep_evaluations'], actual['period'])
            self.assertEqual(expected['sweep_evaluations'],
                             expected['period']+(expected['period']//2 if expected['period'] % 2 == 0 else 0))

    def test_reflection_premises_and_pairing(self):
        for width in range(1, 9):
            root = (width,)+(0,)*(width-1)
            self.assertEqual(reflection(root), root)
            for state in states(width):
                self.assertEqual(reflection(state)[-1], state[-1])
                self.assertEqual(sweep(reflection(sweep(state))), reflection(state))
            orbit, state = [], root
            while not orbit or state != root:
                orbit.append(state)
                state = sweep(state)
            for phase, state in enumerate(orbit):
                self.assertEqual(reflection(state), orbit[-phase % len(orbit)])

    def test_scope_and_invalid_counts(self):
        self.assertEqual(pulse_count_from_orbit_counts(1, 1, 1),
                         {'period': 1, 'epsilon': 0, 'pulses': 1})
        self.assertEqual(pulse_count_from_orbit_counts(4, 6, 1)['epsilon'], 1)
        for args in ((0, 1, 1), (3, 5, 1), (3, 6, 2), (4, 6, 0), (4, 6, 7)):
            with self.assertRaises(ValueError):
                pulse_count_from_orbit_counts(*args)


if __name__ == '__main__':
    unittest.main()
