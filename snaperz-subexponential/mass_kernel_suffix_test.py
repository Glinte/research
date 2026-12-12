import unittest

from mass_kernel_suffix import certify, falls, incoming
from snaperz import height, states, sweep


class SuffixTest(unittest.TestCase):
    def test_all_boundary_inputs(self):
        for n in range(1, 7):
            for x in states(n):
                for i in range(1, n):
                    self.assertIn(sweep(x)[i:], set(incoming(x[i:])))

    def test_certificate(self):
        proof = certify()
        self.assertEqual(len(proof.widths), 436)
        self.assertEqual(proof.widths[0], 1306)
        self.assertEqual(proof.widths[-1], 28)
        self.assertEqual(proof.further_falls, {
            1: (0, 2), 2: (1,), 6: (3,), 16: (7,), 304: (1,), 436: (7,),
        })

    def test_falls_cap(self):
        self.assertEqual(falls((1,)*18+(2, 0), 0), {0})
        with self.assertRaises(ValueError):
            falls((2, 0), 1)

    def test_every_outcome_in_reservoirs(self):
        for k, q, first, more in (
            (1313, 500, 1, 0), (1315, 500, 1, 2), (1314, 500, 2, 1),
            (1316, 500, 6, 3), (1320, 500, 16, 7), (1312, 303, 304, 1),
            (1312, 500, 436, 7),
        ):
            # Start after a full release and use d=500. No second release
            # can occur during this check, even for the short q=303.
            x = (1,)*(k+1)
            for t in range(1, first+more+2):
                if t == q+1:
                    x = (0,)+x[1:]
                x = sweep(x)
                if t < first:
                    self.assertEqual(x[-1], 1)
                elif t <= first+more:
                    self.assertEqual(height(x), 2+t-first)
                else:
                    self.assertLessEqual(height(x), 2+more)


if __name__ == "__main__":
    unittest.main()
