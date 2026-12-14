"""Brute-force the uniform subtrees and lift their levels to packed times."""

from collections import Counter
from itertools import combinations
import unittest

from rank_gap_band_tests import rectangles, witnesses
from rank_gap_forest import Forest, unpack
from rank_gap_profiles import Profiles, band, leaves
from rank_gap_root import graph
from rank_release_images import Lap


def explicit(profiles, v):
    """Choose actual subsets of the children, independently of the counts."""
    group = profiles.forest.children[v]
    kids = [explicit(profiles, e.event) for e in group]
    options = set().union(*kids)
    head = profiles.labels[v]
    if v is not None:
        options.add(((head, 0),))
    # Different terminal labels can never share a profile.
    for terminal in {p[-1] for p in options}:
        group = [{p for p in child if p[-1] == terminal} for child in kids]
        group = [child for child in group if child]
        for k in range(2, len(group)+1):
            for chosen in combinations(group, k):
                for p in set.intersection(*chosen):
                    options.add(((head, k),)+p)
    return options


class ProfileTests(unittest.TestCase):
    def test_subsets(self):
        for n in range(2, 9):
            forest = Forest(n)
            profiles = Profiles(forest)
            self.assertEqual(explicit(profiles, None), profiles.all)

    def test_first_and_common_levels(self):
        for n in range(2, 23):
            for prefix in (True, False):
                forest = Forest(n, prefix=prefix)
                if prefix:
                    productive = graph(n)[0]
                    self.assertTrue(set(productive) <= set(forest.span))
                    self.assertLessEqual(len(forest.span), (n-1)*len(productive))
                for t, a, v in forest.placements():
                    self.assertEqual((t, a), forest.first[v][:2])
                    self.assertTrue(not prefix or a == 0)
                for threshold in (1, 4, 17):
                    profiles = Profiles(forest, threshold)
                    self.assertEqual(len(profiles.all),
                                     sum(d >= threshold for d in forest.span.values()))
                    for p in profiles.all:
                        paths = list(profiles.realize(p))
                        self.assertEqual(len(paths), leaves(p))
                        self.assertEqual(len({path[-1].row for path in paths}), len(paths))
                        for path in paths:
                            self.assertEqual(tuple(profiles.labels[v] for v in path),
                                             tuple(label for label, _ in p))
                        for depth, (label, _) in enumerate(p):
                            nodes = list(dict.fromkeys(path[depth] for path in paths))
                            if label.cut == 0:
                                continue
                            end = 0
                            for v in nodes:
                                time = forest.first[v][0]
                                self.assertLessEqual(end, time-forest.span[v])
                                end = time
                        for (a, m), (b, _) in zip(p, p[1:]):
                            if a.cut == 0:
                                continue
                            self.assertGreater(m, 1)
                            self.assertLess(b.scale, a.scale)
                            self.assertTrue(b.right <= a.cut or b.left >= a.cut)
                            self.assertEqual(a.site < b.site, a.cut < b.cut)

    def test_bands(self):
        for n in (12, 19, 25, 28, 29, 31):
            profiles = Profiles(Forest(n))
            for p in profiles.all:
                for i, (x, _) in enumerate(p):
                    if not x.cut:
                        continue
                    for y, _ in p[i+1:]:
                        drop = x.right-x.left-y.right+y.left
                        if 2*drop <= y.scale:
                            self.assertEqual(x.left, y.left)
                            self.assertLessEqual(y.right, x.cut)
                top, bottom = p[0][0], p[-1][0]
                if not top.cut:
                    self.assertFalse(band(p))
                    continue
                delta = top.right-top.left-bottom.right+bottom.left+top.scale-bottom.scale
                self.assertEqual(band(p), range(delta+1, bottom.scale//2+1))
        self.assertEqual(leaves(profiles.best()), 120)
        self.assertEqual(len(profiles.all), 59350)

    def test_local_criteria(self):
        for n in [*range(2, 20), 25, 28, 31]:
            lap = Lap(n)
            forest = Forest(n)
            profiles = Profiles(forest)
            first = {(t, a+v.cut): profiles.labels[v]
                     for v, (t, a, _) in forest.first.items()}
            last = [0]*(n+1)
            rectangles_seen = Counter()
            for t, mask in enumerate(lap.masks, 1):
                for i in range(1, n):
                    if mask >> i & 1:
                        last[i] = t
                    label = first.get((t, i))
                    if label:
                        # Both exteriors are free here, including the current tick.
                        begin = max(last[label.left], last[label.right])
                        rectangles_seen[begin, label] += 1
            self.assertEqual(profiles.common(), max(rectangles_seen.values()))
            for h in (1, 2):
                direct = max((1 << p[-1][0].scale for p in profiles.all
                              if len(p) == h+1 and band(p)
                              and all(m == 2 for label, m in p[:-1])), default=1)
                self.assertEqual(profiles.local(h), direct)
        self.assertEqual((profiles.common(), profiles.local(1), profiles.local(2)),
                         (115, 256, 1))

    def test_degree(self):
        for n in range(2, 19):
            lap = Lap(n)
            q = max(rectangles(lap, list(witnesses(lap)), 1, 1)[0])
            forest = Forest(n)
            degree = len(forest.children[None])
            for v in forest.span:
                children = {link.event for link in unpack(v)[1]}
                degree = max(degree, len(children))
            self.assertLessEqual(q, degree+n-1)
            self.assertLessEqual(degree, (n-1)**2*q)
