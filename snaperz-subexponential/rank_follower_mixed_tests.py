"""Evaluate the local incident-valley rules on short arbitrary chains."""

from itertools import product
from unittest import TestCase

from rank_follower_chain_tests import rule


def permitted_splits(hs, bs):
    """Truncate frozen heights beyond the last testable comparison."""
    top = max(hs)
    states = {(0, ())}
    for j, (h, k, b) in enumerate(zip(hs, hs[1:], bs)):
        states = {(s, bits + (s > h+1,))
                  for r, bits in states
                  for s in range(max(h, k)+1, top+4)
                  if not j or rule(bs[j-1], r-h, b, s-h)}
    return {bits+(s > hs[-1]+1,) for s, bits in states}


def segments(hs, bs):
    """Yield half-open index bounds and whether a cut points into the segment."""
    a = 0
    entered = False
    for j, (h, k, b) in enumerate(zip(hs, hs[1:], bs)):
        if b >= 3 and abs(h-k) >= 2:
            yield a, j+1, entered or h < k
            a = j+1
            entered = k < h
    yield a, len(hs), entered


class MixedTest(TestCase):
    def test_short_chains(self):
        for size in range(1, 5):
            for hs in product(range(4), repeat=size+1):
                for bs in product((1, 2, 3), repeat=size):
                    outcomes = permitted_splits(hs, bs)
                    if len(outcomes) <= 1:
                        continue
                    parts = list(segments(hs, bs))
                    free = sum(not entered for _, _, entered in parts)
                    self.assertLessEqual(len(outcomes), 2**free)
                    self.assertLessEqual(free, 1+(len(parts)-1)//2)
                    for a, e, entered in parts:
                        seen = {bits[a:e] for bits in outcomes}
                        if len(seen) > 1:
                            self.assertFalse(entered)
                            top = max(hs[a:e])
                            lower = tuple(h < top for h in hs[a:e])
                            self.assertEqual(seen, {lower, (True,)*(e-a)})

    def test_independent_under_local_rules(self):
        outcomes = permitted_splits((3, 1, 1, 3), (3, 2, 3))
        self.assertEqual(outcomes, {(a, True, True, b)
                                    for a, b in product((False, True), repeat=2)})
