import unittest
from unittest.mock import patch

from coupled_checkpoints import Calculation, count
from eroding_prefix import erase_step
from parity_layers import parity_count
from snaperz import sweep


class CoupledChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out = count()

    def test_answers(self):
        for n in (50, 69):
            self.assertEqual(self.out[f"width{n}"], parity_count(n))
        self.assertEqual(self.out["scans"], (293550, 249191))
        self.assertEqual(self.out["work"]["ordinary_sweeps"], 82674)
        self.assertEqual(self.out["cycles"], [(8, 6), (14, 12), (7, 6), (13, 129), (27, 3430)])

    def test_literal_target_and_checkpoint(self):
        a, b = self.out["common49"]
        self.assertEqual((a, b), (73087, 366636))
        self.assertEqual(self.out["common42"], (1890, 73059))
        self.assertEqual(self.out["reflected42"], (366775, 437842))
        self.assertEqual(self.out["terminal_gap"], 293552)
        x, y = (1,)*50, (1,)*69
        for t in range(1, self.out["reflected42"][1]+1):
            y = sweep(y)
            if t > b+2:
                continue
            x = sweep(x)
            if 1890 <= t <= 73059:
                self.assertEqual(x[:42], y[:42])
            if a <= t <= b:
                self.assertEqual(x[:49], y[:49])
            if a-1 <= t <= b+2:
                self.assertEqual(x[-1], int(t in (a-1, b+2)))
        self.assertEqual(self.out["restart69"], y)
        self.assertEqual(self.out["terminal_target"], x)

    def test_erasure(self):
        x = (1,)*64
        for t in range(self.out["erasure64"]):
            self.assertTrue(x)
            x = erase_step(x)
        self.assertFalse(x)
        self.assertEqual(self.out["erasure64"], self.out["width50"]["pulses"])

    def test_guards(self):
        with self.assertRaises(ValueError):
            Calculation().power((1,), 1, quiet=True)
        with patch.object(Calculation, "reflect", lambda _, x: x):
            with self.assertRaises(ValueError):
                count()
