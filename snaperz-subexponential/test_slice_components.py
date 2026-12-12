from collections import Counter
import unittest

from slice_components import clock_lift, component_sizes, components, core_label
from snaperz import catalan_number


class ComponentTests(unittest.TestCase):
    def test_components(self):
        for total in range(10):
            labels = set()
            sizes = Counter()
            for component in components(total):
                keys = {core_label(u) for u, v in component}
                self.assertEqual(len(keys), 1)
                label = keys.pop()
                self.assertNotIn(label, labels)
                labels.add(label)
                sizes[len(component)] += 1
            self.assertEqual(sizes, component_sizes(total))
            self.assertEqual(sum(k*v for k, v in sizes.items()),
                             catalan_number(total+1))

    def test_clock_lift(self):
        for h in (1, 2, 3, 5, 6, 12, 35):
            for n in range(1, 9):
                self.assertEqual(clock_lift(n, h),
                                 h*(catalan_number(n)+catalan_number(n-1)))
