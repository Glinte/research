import unittest

from local_score_obstruction import sector
from native_delay_line import NativeDelayLine, FLUX
from native_reflection import (NativeReflection, BlockWord, reflection_certificate,
                               W, RETURNED_HEAD)
from scalar_counter import _advance
from sixteen_section import is_catalan


class NativeReflectionTests(unittest.TestCase):
    def test_local_and_affine_certificate(self):
        certificate = reflection_certificate()
        self.assertEqual(certificate['packet_transport']['parameter_samples_used'], 0)
        self.assertEqual(certificate['packet_transport']['affine_gates_checked'], 360)

    def test_independent_complete_excursions_and_milestones(self):
        for k in range(24, 121, 6):
            result = NativeReflection(k)
            milestones = {}
            for time, word in result.milestones():
                self.assertEqual(word.mass, result.width)
                self.assertEqual(word.width, result.width)
                state = word.materialize()
                self.assertTrue(is_catalan(state))
                self.assertEqual(sector(state), 0)
                if time in milestones:
                    self.assertEqual(milestones[time], state)
                milestones[time] = state
            state = list(result.initial().materialize())
            for time in range(result.elapsed_sweeps+1):
                if time in milestones:
                    self.assertEqual(tuple(state), milestones[time])
                self.assertEqual(state[-1], 0)
                if time < result.elapsed_sweeps:
                    _advance(state)
            self.assertEqual(tuple(state), result.endpoint().materialize())

    def test_composition_with_single_deficit_transport(self):
        for k in (24, 30, 60):
            reflection = NativeReflection(k)
            capacity = NativeDelayLine(k).capacity
            for rank in (1, capacity//2, capacity):
                line = NativeDelayLine(k, (rank,))
                self.assertEqual(line.state_at(6*rank), reflection.initial().materialize())
                combined = reflection.from_single_deficit(rank)
                self.assertEqual(combined['elapsed_sweeps'], 6*(rank+k))
                self.assertEqual(combined['endpoint'], reflection.endpoint())

    def test_packet_identity_with_large_excesses(self):
        for a, b in ((0, 0), (1, 3), (2, 4), (10**100, 10**80+7)):
            packet = (5+a, 5+b)+W[2:]
            state = list(W+packet)
            for time in range(30):
                incoming = FLUX[(time+2) % 6]
                state[0] += incoming
                right = 4+FLUX[(time+1) % 6]
                state.append(right)
                _advance(state)
                self.assertEqual(state.pop()-right, incoming)
            self.assertEqual(tuple(state), packet+W)

    def test_symbolic_word_and_explicit_limits(self):
        k = 6*10**100
        reflection = NativeReflection(k)
        word = reflection.endpoint()
        self.assertEqual(word.mass, word.width)
        self.assertEqual(tuple(word.coordinate(i) for i in range(10)), RETURNED_HEAD)
        self.assertEqual(word.coordinate(k+4), 1)
        self.assertEqual(word.coordinate(k+13), 1)
        self.assertEqual(word.coordinate(k+14), 0)
        self.assertEqual(word.coordinate(word.width-1), 0)
        self.assertEqual(reflection.elapsed_sweeps, 36*10**100)
        with self.assertRaises(ValueError):
            word.materialize()
        for k in (-1, 0, 18, 25, True):
            with self.assertRaises(ValueError):
                NativeReflection(k)
        for blocks in ((((), 1),), (((0,), -1),), (((True,), 1),)):
            with self.assertRaises(ValueError):
                BlockWord(blocks)


if __name__ == '__main__':
    unittest.main()
