import unittest

from arithmetic_return_family import Family, section_return
from mass_kernel_family import packed_candidates, probe, reduce
from snaperz import states


class FamilyTest(unittest.TestCase):
    def test_literal_inductions(self):
        examples = 0
        for d in range(6):
            for q in range(8):
                source = Family(d, q)
                for k in range(1, 7):
                    target = reduce(source, k)
                    if target is None:
                        continue
                    for m in range(1, 5):
                        for row in states(m):
                            result = section_return(source, row, k)
                            x, ticks = target.step(result["normalized_input"])
                            self.assertEqual((x, ticks), (result["normalized_output"],
                                                         result["duration"]))
                            examples += 1
        self.assertGreater(examples, 1000)

    def test_transitivity(self):
        for d in range(7):
            for q in range(10):
                source = Family(d, q)
                direct = [None]+[reduce(source, k) for k in range(1, 10)]
                for k, first in enumerate(direct):
                    if first is not None:
                        for j in range(1, 10-k):
                            self.assertEqual(reduce(first, j), direct[k+j])

    def test_large_q(self):
        for k in (*range(1, 18), 31, 32, 48):
            for q in (435, 436, 450, 451, 452):
                for d in (0, 1, 31):
                    source = Family(d, q)
                    contact = probe(source, k)
                    expected = None if contact is None else Family(d+2*k, contact-1)
                    self.assertEqual(reduce(source, k), expected)

    def test_packed(self):
        a, b, c, e = packed_candidates()
        self.assertEqual((len(a), len(b)), (54, 27))
        self.assertEqual(c, [7, 15, 435])
        self.assertEqual(e, [435])
        self.assertEqual(reduce(Family(31, 451), 16), Family(63, 435))
        for k in range(1, 1308):
            self.assertIsNone(reduce(Family(31, 435), k))

    def test_big_parameters(self):
        d = 10**1200+7
        self.assertEqual(reduce(Family(d, 0), 1), Family(d+2, d))
        self.assertIsNone(reduce(Family(d, d), 16))
        self.assertIsNone(reduce(Family(d, 0), d))
        self.assertEqual(reduce(Family(2, 0), 25), Family(52, 13170))


if __name__ == "__main__":
    unittest.main()
