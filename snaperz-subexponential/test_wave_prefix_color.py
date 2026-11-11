import unittest

from bounded_four_wave import wave_period, wave_state
from cubic_boolean_invariants import second_color
from snaperz import sweep


class WavePrefixColorTests(unittest.TestCase):
    def test_every_wave_phase_and_its_arrival(self):
        for width in range(5, 101):
            for phase in range(wave_period(width)):
                wave = wave_state(width, phase)
                a, b, c = wave[:3]
                self.assertGreater(a, 0)
                self.assertIn(b, (0, 2, 3))
                self.assertTrue(b != 0 or c > 0)
                source = (1,) + wave
                self.assertEqual(second_color(source), 1)
                self.assertEqual(second_color(sweep(source)), 1)


if __name__ == '__main__':
    unittest.main()
