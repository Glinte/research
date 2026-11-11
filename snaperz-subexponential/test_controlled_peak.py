import itertools
import unittest

from controlled_peak import (
    delete, fibre_update, height, lift, lifted_step, occupancies,
    particle_step, positions, run_controls, velocity,
)
from mass_prefix import partial_sweep, project
from snaperz import states, sweep


class ControlledPeakTests(unittest.TestCase):
    def test_all_states_through_eight(self):
        for n in range(1, 9):
            for state in states(n):
                particles = positions(state)
                self.assertEqual(occupancies(particles), state)
                for stopped, operation in ((False, sweep), (True, partial_sweep)):
                    actual = operation(state)
                    self.assertEqual(occupancies(particle_step(particles, stopped)), actual)
                    if n > 1:
                        base, fibre = delete(state)
                        self.assertEqual(lift(base, fibre), state)
                        self.assertEqual(lift(*lifted_step(base, fibre, stopped)), actual)
                if n > 1:
                    self.assertEqual(project(sweep(state), n - 1), project(partial_sweep(state), n - 1))

    def test_controlled_composition_preserves_three_outputs(self):
        for n in range(1, 6):
            for state in states(n):
                for controls in itertools.product((False, True), repeat=4):
                    current, parity = state, 0
                    for control in controls:
                        parity ^= current[-1]
                        current = (partial_sweep if control else sweep)(current)
                    got = run_controls(positions(state), controls)
                    self.assertEqual(got, (positions(current), 4, parity))
                    first = run_controls(positions(state), controls[:2])
                    second = run_controls(first[0], controls[2:])
                    self.assertEqual(got, (second[0], first[1] + second[1], first[2] ^ second[2]))

    def test_one_step_causal_prefix(self):
        for n in range(2, 9):
            outputs = {}
            for state in states(n):
                particles = positions(state)
                for stopped in (False, True):
                    result = particle_step(particles, stopped)
                    for retained in range(1, n):
                        key = particles[:retained + 1]
                        expected = outputs.setdefault(key, result[:retained])
                        self.assertEqual(result[:retained], expected)

    def test_control_influence_bound_is_sharp(self):
        # First choice can reach exactly one smaller mass label per step.
        for n in range(2, 12):
            full = held = positions((n,) + (0,) * (n - 1))
            full = particle_step(full)
            held = particle_step(held, True)
            for elapsed in range(1, n):
                self.assertEqual(full[:n - elapsed], held[:n - elapsed])
                self.assertNotEqual(full[n - elapsed], held[n - elapsed])
                full, held = particle_step(full), particle_step(held)

    def test_stopped_sweep_has_nontrivial_cycle(self):
        cycle = ((1, 2, 1, 0, 1), (3, 0, 1, 0, 1), (2, 2, 0, 0, 1))
        for state, following in zip(cycle, cycle[1:] + cycle[:1]):
            self.assertEqual(partial_sweep(state), following)
            self.assertEqual(occupancies(particle_step(positions(state), True)), following)

    def test_empty_word_and_single_particle(self):
        self.assertEqual(run_controls((0,), ()), ((0,), 0, 0))
        self.assertEqual(run_controls((0,), (True, False, True)), ((0,), 3, 1))
        self.assertEqual(lift((1,), 0), (1, 1))
        self.assertEqual(lift((1,), 1), (2, 0))
        self.assertEqual(fibre_update(1, 1, 0, False), 0)
        self.assertEqual(fibre_update(1, 1, 0, True), 1)

    def test_validation_and_unreachable_carrier(self):
        for state in ((), (0, 2), (1, 0), (True,), (-1, 3)):
            with self.assertRaises(ValueError):
                positions(state)
        for particles in ((), (1,), (0, 2), (0, 1, 0), (False,)):
            with self.assertRaises(ValueError):
                occupancies(particles)
        with self.assertRaises(ValueError):
            velocity(0, 1, False)
        with self.assertRaises(ValueError):
            lift((1,), 2)
        with self.assertRaises(ValueError):
            delete((1,))


if __name__ == "__main__":
    unittest.main()
