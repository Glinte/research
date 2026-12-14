"""Direct checks of integer feasibility for independent repetitions."""

from itertools import product
from random import Random
from unittest import TestCase

from rank_power_box import box_point


def satisfies(x, equations):
    return all(
        sum(a * b for a, b in zip(row, x, strict=True)) == rhs for row, rhs in equations
    )


class BoxTests(TestCase):
    def test_literal(self):
        rng = Random(1977)
        for _ in range(500):
            bounds = [rng.randrange(5) for _ in range(rng.randrange(6))]
            equations = [
                ([rng.randrange(-7, 8) for _ in bounds], rng.randrange(-18, 19))
                for _ in range(rng.randrange(4))
            ]
            point = box_point(bounds, equations)
            if point is None:
                self.assertFalse(any(
                    satisfies(x, equations) for x in product(*(range(b + 1) for b in bounds))
                ))
            else:
                self.assertTrue(satisfies(point, equations))
                self.assertTrue(all(isinstance(x, int) and 0 <= x <= b
                                    for x, b in zip(point, bounds, strict=True)))

    def test_degenerate_slices(self):
        n = 2**103 + 1
        self.assertEqual(box_point([n, 0, n], [((1, 1, 1), 2*n)]), (n, 0, n))
        self.assertIsNone(box_point([0, n], [((1, 2), n)]))
        self.assertIsNone(box_point([1, 1, 1], [((1, 1, 1), 2), ((2, 2, 2), 3)]))
        self.assertIsNone(box_point([], [((), 1)]))
        self.assertEqual(box_point([], [((), 0)]), ())

    def test_several_large_clocks(self):
        a = 2**119 + 7
        b, c = a + 2, a + 4
        # The common time is -1 modulo all three pairwise coprime periods.
        equations = [((a, -b, 0), b - a), ((a, 0, -c), c - a)]
        bounds = [b*c-1, a*c-1, a*b-1]
        self.assertEqual(box_point(bounds, equations), tuple(bounds))
        bounds[1] -= 1
        self.assertIsNone(box_point(bounds, equations))
