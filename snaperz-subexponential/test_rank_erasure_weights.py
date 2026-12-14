"""Finite checks for weighted bundle selection and dyadic time cuts."""

from fractions import Fraction
from itertools import accumulate, pairwise, product
from unittest import TestCase


def score(weights, chosen):
    if not chosen:
        return 0
    return -weights[chosen[0]] + sum(
        2 * min(weights[i : j + 1]) - weights[j] for i, j in pairwise(chosen)
    )


def select(weights, lower, upper):
    """Construct a selection and check both steps of the induction at every run."""
    assert lower > 0 and all(lower <= w <= upper for w in weights)

    def visit(lo, hi, floor):
        raised = 3 * floor / 2
        hits = []
        for i in range(lo, hi):
            if weights[i] < raised and (not hits or i >= hits[-1] + 2):
                hits.append(i)

        chosen = []
        subtotal = kept = 0
        start = lo
        for hit in hits + [hi + 1]:
            # Skip both immediate neighbours, including any shared neighbour.
            stop = hit - 1
            if start < stop:
                assert min(weights[start:stop]) >= raised
                sub, value = visit(start, stop, raised)
                chosen.extend(sub)
                subtotal += value
                kept += stop - start
            if hit < hi:
                chosen.append(hit)
            start = hit + 2

        k = len(hits)
        assert k <= hi - lo - kept <= 3 * k
        assert all(j >= i + 2 for i, j in pairwise(chosen))
        value = score(weights, chosen)
        guarantee = subtotal + k * floor / 2 - 2 * floor
        assert value >= guarantee
        if value < 0:
            chosen, value = [], 0

        # Use the worst permitted run count and discard cost in the induction.
        s = value / floor
        assert k <= 2 * s + 4
        assert k + 1 + subtotal / raised <= 2 * s + 5
        inherited = 3 * k + 24 * (upper / raised) ** 6 * (2 * s + 5)
        assert hi - lo <= inherited <= 24 * (upper / floor) ** 6 * (1 + s)
        return chosen, value

    return visit(0, len(weights), Fraction(lower))


def alternatives(n):
    """Enumerate all separated subsets independently of the recursion."""
    for bits in range(1 << n):
        if not bits & (bits >> 1):
            yield [i for i in range(n) if bits & (1 << i)]


def rounded(gaps, b, upper, lower, origin):
    """Select bundles by the logarithms of their largest dyadic gap scales."""
    maxima = [
        max(range(i, i + b), key=gaps.__getitem__) for i in range(0, len(gaps), b)
    ]
    # Measure all weights in units of log(2) for exact grid exponents.
    logs = [gaps[i].bit_length() - 1 for i in maxima]
    grids = [1 << z for z in logs]
    chosen, _ = select([upper - z for z in logs], lower, upper)
    times = list(accumulate(gaps, initial=origin))
    cuts = []
    for i in chosen:
        gap = maxima[i]
        t = (times[gap] // grids[i] + 1) * grids[i]
        cuts.append((i, gap, t))
    return grids, cuts


class WeightTest(TestCase):
    def test_short_lists(self):
        for n in range(8):
            options = list(alternatives(n))
            for weights in product(range(2, 6), repeat=n):
                chosen, value = select(weights, 2, 5)
                self.assertIn(chosen, options)
                self.assertEqual(value, score(weights, chosen))
                values = [
                    2 * sum(min(weights[i : j + 1]) for i, j in pairwise(indices))
                    - sum(weights[i] for i in indices)
                    for indices in options
                ]
                self.assertEqual(value, values[options.index(chosen)])
                self.assertLessEqual(0, value)
                self.assertLessEqual(value, max(values))

    def check_cuts(self, gaps, b, upper, lower, origin):
        n = len(gaps) // b
        grids, cuts = rounded(gaps, b, upper, lower, origin)
        times = list(accumulate(gaps, initial=origin))
        for i, grid in enumerate(grids):
            biggest = max(gaps[i * b : (i + 1) * b])
            self.assertLessEqual(grid, biggest)
            self.assertLess(biggest, 2 * grid)
        for i, gap, t in cuts:
            self.assertEqual(gap // b, i)
            self.assertEqual(gaps[gap], max(gaps[i * b : (i + 1) * b]))
            self.assertLess(times[gap], t)
            self.assertLessEqual(t, times[gap + 1])
            self.assertEqual(t % grids[i], 0)
        for (i, start, t), (j, end, u) in pairwise(cuts):
            # The first gap's growth precedes the cut. The last one's follows it.
            self.assertGreaterEqual(end - start, b)
            limit = 2 * n * b * max(grids[i : j + 1])
            self.assertLessEqual(1, u - t)
            self.assertLessEqual(u - t, limit)
            # Every possible end is a multiple of the right-hand grid.
            count = (t + limit) // grids[j] - t // grids[j]
            self.assertLessEqual(1, u // grids[j] - t // grids[j])
            self.assertLessEqual(u // grids[j] - t // grids[j], count)
            self.assertLessEqual(count, limit // grids[j] + 1)
        return cuts

    def test_small_grids(self):
        for gaps in product((1, 4, 9), repeat=8):
            self.check_cuts(gaps, b=1, upper=7, lower=4, origin=3)
            self.check_cuts(gaps, b=2, upper=7, lower=4, origin=11)

    def test_large_grids(self):
        # Long high-weight runs on both sides of isolated low-weight hits.
        for b, shift in ((3, 5), (11, 150)):
            gaps = []
            for i in range(1025):
                block = [1] * b
                z = shift if i % 64 == 0 else (i % 3)
                block[i % b] = (1 << z) + (i % (1 << z))
                gaps.extend(block)
            cuts = self.check_cuts(gaps, b, shift + 1, 1, 2**shift - 1)
            self.assertGreater(len(cuts), 100)

    def test_uniform_weights(self):
        # Large enough that the bound requires a strictly positive score.
        for w in (Fraction(2, 3), 101):
            chosen, value = select([w] * 1001, w, w)
            self.assertEqual(chosen, list(range(0, 1001, 2)))
            self.assertEqual(value, 499 * w)
