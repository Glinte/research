import unittest
from random import Random

from cut_time_freeze import CRITICAL, NATIVE, certificate, evolve


class FreezeTests(unittest.TestCase):
    def test_local_certificates(self):
        for code, peel, shift in (
            (CRITICAL, (860, 4), (1744, 5)),
            (NATIVE, (696, 4), (1376, 5)),
        ):
            self.assertEqual(certificate(code), peel)
            self.assertEqual(certificate(code, translate=True), shift)

    def test_iterated_boundary(self):
        rng = Random(4003)
        for code in (CRITICAL, NATIVE):
            g = len(code.rows)
            bits = [rng.randrange(2) for _ in range(10 * g)]
            message = code.encode(bits)
            start = len(message)
            y = message + (9,) + (1,) * 255
            for r in range(1, 21):
                y = evolve(y, code.steps)
                left = start - r * code.pitch
                self.assertEqual(y[left : start + 1], code.tail(bits[-r:], 9))
                self.assertEqual(
                    y[left - code.width : left], code.encode(bits[-r - g : -r])
                )
                self.assertEqual(y[start + 1 : start + 3], (1, 1))

    def test_cancellation(self):
        for code in (CRITICAL, NATIVE):
            for r in range(1, 19):
                a, b = [code.tail([1] + [v] * r + [0]) for v in (0, 1)]
                diff = [i for i in range(len(a)) if a[i] != b[i]]
                self.assertEqual(diff, [code.pitch, (r + 1) * code.pitch])
                self.assertEqual(sum(a), sum(b))
