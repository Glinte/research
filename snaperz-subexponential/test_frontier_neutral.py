import unittest

from frontier_neutral import Neutral, local, verify


class NeutralTests(unittest.TestCase):
    def test_scanner(self):
        self.assertTrue(verify())

    def test_period_and_access(self):
        for boxes, z, b, delay in (((1, 0, 0), 1, 1, 1),
                                    ((0, 2, 0), 2, 1, 3),
                                    ((0, 1, 0, 2, 0), 1, 0, 1)):
            block = Neutral(boxes, z, b, delay)
            result = block.count()
            letters, controller, phase, rem, seen = block.boundary(0)
            self.assertEqual((rem, seen), (0, 0))
            initial = letters, controller, phase
            time = steps = returns = 0
            while True:
                k = block.spacing(phase)
                elapsed = 3*k+4+letters[0]
                if steps < 2*len(letters) or steps % 1021 == 0:
                    offset = (129375*steps+8) % elapsed
                    laps = 10**80
                    self.assertEqual(block.boundary(time+offset+laps*result.period),
                                     (letters, controller, phase, offset,
                                      returns+laps*result.section_returns))
                out, controller = local(letters[0], controller)
                letters = letters[1:] + (out,)
                phase = (phase+1) % block.slots
                steps += 1
                time += elapsed
                returns += k+1
                if (letters, controller, phase) == initial:
                    break
                self.assertLess(time, result.period)
            self.assertEqual((time, returns), (result.period, result.section_returns))

    def test_validation(self):
        for args in (((0, 0, 0), 1, 1, 1), ((1, 0, 0), 0, 0, 1),
                     ((1, 0, 0), 2, 3, 1), ((1, 1, 1), 2, 1, 0)):
            with self.assertRaises(ValueError):
                Neutral(*args)
