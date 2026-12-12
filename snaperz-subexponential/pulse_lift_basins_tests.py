import itertools
import unittest

from pulse_lift_basins import clamp, label, packing_time, unit_wall, witness
from pulse_lift_extension import Section, sweep, tie_return, words


def profiles():
    for m in range(4):
        yield from itertools.product((1, 2, 3), repeat=m)
    yield from ((1,)*6, (2,)*5, (1, 2, 1, 1, 3))


def eventual(x, k):
    rows = []
    while x not in rows:
        rows.append(x)
        x = clamp(x, k)
    return min(rows[rows.index(x):])


def barrier(x, k):
    """Inspect every actual gap on a full ordinary orbit."""
    y = x
    possible = set(range(1, len(x)))
    while True:
        possible = {j for j in possible if y[j]-y[j-1] > k[j-1]}
        y = sweep(y, k)
        if y == x:
            return max(possible, default=None)


def orbit_classes(domain, maps):
    unseen = set(domain)
    classes = set()
    while unseen:
        todo = [unseen.pop()]
        for x in todo:
            for g in maps:
                y = g(x)
                if y in unseen:
                    todo.append(y)
                    unseen.remove(y)
        classes.add(frozenset(todo))
    return classes


class BasinTests(unittest.TestCase):
    def test_labels(self):
        for k in profiles():
            labels = {}
            for x in words(k):
                end = eventual(x, k)
                key = label(x, k)
                self.assertEqual(labels.setdefault(key, end), end)
                self.assertEqual(key and key[0], barrier(x, k))
                self.assertEqual(key is None, packing_time(x, k) is not None)
                self.assertEqual(label(sweep(x, k), k), key)
                self.assertEqual(label(clamp(x, k), k), key)
            self.assertEqual(len(labels), len(set(labels.values())))

    def test_packed_prefix(self):
        for k in profiles():
            for x in words(k):
                item = witness(x, k)
                if item is None:
                    continue
                y, ell, ticks = item
                z = x
                for t in range(ticks):
                    z = clamp(z, k)
                    y = sweep(y, ell)
                    self.assertEqual(y[:len(x)], z)
                self.assertEqual(y[:len(x)], (0,)*len(x))

    def test_adjacent_thresholds(self):
        for k in profiles():
            domain = list(words(k))
            classes = {}
            for x in domain:
                classes.setdefault(label(x, k), set()).add(x)
            required = {frozenset(c) for c in classes.values()}
            section = Section(k)
            for ell in (1, 2, 10**40+3):
                maps = [lambda x, q=q: section.visit(x, q)[0].endpoint
                        for q in (ell, ell+1)]
                self.assertEqual(orbit_classes(domain, maps), required)

    def test_small_support(self):
        for m in range(6, 11):
            for first in (1, 2, 4):
                for last in (1, 2, 3):
                    k = (first,)*(m-2)+(last,)
                    s = [(0,)*r+(1,)*(m-r) for r in range(1, m+1)]
                    for j, x in enumerate(s):
                        self.assertEqual(unit_wall(x, k), s[j-1])
                    # This check needs no large catalogue.
                    image = [tie_return(x, k, 1).endpoint for x in s]
                    self.assertEqual(image[-1], s[-2])
                    self.assertEqual(set(image) & set(s),
                                     set(s[-3:-1] if last == 1 else [s[-2]]))
                    if last == 1:
                        self.assertEqual(image[0], s[-3])
                    self.assertEqual(tie_return(s[0], k, 2).endpoint, s[-2])


if __name__ == '__main__':
    unittest.main()
