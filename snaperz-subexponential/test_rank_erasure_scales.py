"""Finite checks for the padded erasure code and the comparable-gap cuts."""

from collections import Counter
from itertools import accumulate, pairwise, product
from unittest import TestCase

from test_rank_release_renewal import action, decode, encode, records


def path(v, operations, unit):
    """Include the input and stop before the first failed operation."""
    yield v
    for grow in operations:
        if grow or v:  # Waiting on the empty word is padding.
            v = action(v, grow, unit)
            if v is None:
                break
        yield v


def growth_gaps(operations):
    starts = [i for i, grow in enumerate(operations) if grow]
    return tuple(b - a for a, b in zip(starts, starts[1:] + [len(operations)]))


def majorant(fresh):
    """Coefficients of (E + z E/(2-E))/(2-E) through the given degree."""

    def divide(numerator):
        out = []
        for i, a in enumerate(numerator):
            out.append(a + sum(fresh[j] * out[i - j] for j in range(1, i + 1)))
        return out

    completed = [0] + divide(fresh)[:-1]
    return divide([a + b for a, b in zip(fresh, completed)])


class InitialWaitTest(TestCase):
    def split(self, operations, rows, unit, fresh):
        """Return the list of nonempty E factors and one final tagged term."""
        h = len(operations)
        prefix = list(path(rows[0], (False,) * h, unit))
        s = len(prefix) - 1
        tail = list(path((), operations[:s], unit))
        self.assertEqual(len(tail), s + 1)
        self.assertEqual(rows[: s + 1], [x + y for x, y in zip(prefix, tail)])

        block = growth_gaps(operations[:s])
        self.assertIn(block, fresh)
        if s == h:
            return (), "fresh", (block,)
        if not block:
            self.assertTrue(operations[s])
            gaps = growth_gaps(operations[s:])
            code = encode(rows[s], gaps, unit)
            self.assertTrue(all(b in fresh for b in code))
            self.assertTrue(all(code[:-1]))
            self.assertEqual(decode(rows[s], h - s, code, unit), gaps)
            return (), "completed", code
        rest, tag, last = self.split(operations[s:], rows[s:], unit, fresh)
        return (block,) + rest, tag, last

    def test_padded_code(self):
        for unit in (1, 2):
            horizon = 7
            fresh = {g for g, _ in records((), horizon, unit)}
            counts = Counter(map(len, fresh))
            bound = majorant([counts[i] for i in range(horizon + 1)])
            cases = set()
            for width in range(5):
                for v in product(range(4), repeat=width):
                    for h in range(horizon + 1):
                        seen = set()
                        sizes = Counter()
                        for ops in product((False, True), repeat=h):
                            rows = list(path(v, ops, unit))
                            if len(rows) != h + 1:
                                continue
                            code = self.split(ops, rows, unit, fresh)
                            self.assertNotIn(code, seen)
                            seen.add(code)
                            first, tag, last = code
                            cases.add((bool(first), tag))
                            m = sum(map(len, first + last)) + (tag == "completed")
                            self.assertEqual(m, sum(ops))
                            sizes[m] += 1
                        for m, count in sizes.items():
                            self.assertLessEqual(count, bound[m])
            self.assertEqual(cases, set(product((False, True), ("fresh", "completed"))))


def select(labels, bins, pairs):
    """Choose 2K+1 bundles in a stretch bounded by their common label."""
    width = 2 * pairs + 1
    lo, hi = 0, len(labels)
    for top in reversed(range(bins)):
        hits = [i for i in range(lo, hi) if labels[i] == top]
        if len(hits) >= width:
            return hits[:width]
        lo, hi = next(
            (a + 1, b)
            for a, b in zip([lo - 1] + hits, hits + [hi])
            if b - a - 1 >= width**top
        )
    raise AssertionError("no sufficiently long stretch")


def rounded_cuts(gaps, bundle, ratio, bins, pairs):
    """Return all marked bundles and the gap index and tick of each cut."""
    count = (2 * pairs + 1) ** bins
    maxima = [
        max(range(i, i + bundle), key=gaps.__getitem__)
        for i in range(0, count * bundle, bundle)
    ]
    ends = [ratio**i for i in range(1, bins + 1)]
    labels = [next(j for j, end in enumerate(ends) if gaps[i] < end) for i in maxima]
    marked = select(labels, bins, pairs)
    grid = ratio ** labels[marked[0]]
    starts = list(accumulate(gaps, initial=0))
    cuts = []
    for i in marked[::2]:
        gap = maxima[i]
        cuts.append((gap, (starts[gap] // grid + 1) * grid))
    return marked, grid, cuts


class BundleTest(TestCase):
    def check_cuts(self, gaps, bundle, ratio, bins, pairs):
        marked, grid, cuts = rounded_cuts(gaps, bundle, ratio, bins, pairs)
        count = (2 * pairs + 1) ** bins
        self.assertEqual(len(marked), 2 * pairs + 1)
        self.assertEqual(sorted(set(marked)), marked)
        self.assertIn(grid, [ratio**i for i in range(bins)])
        for i in range(marked[0], marked[-1] + 1):
            largest = max(gaps[i * bundle : (i + 1) * bundle])
            self.assertLess(largest, grid * ratio)
            if i in marked:
                self.assertGreaterEqual(largest, grid)
        times = list(accumulate(gaps, initial=0))
        self.assertEqual(len(cuts), pairs + 1)
        for i, (gap, t) in zip(marked[::2], cuts):
            self.assertEqual(gap // bundle, i)
            self.assertEqual(gaps[gap], max(gaps[i * bundle : (i + 1) * bundle]))
            self.assertLess(times[gap], t)
            self.assertLessEqual(t, times[gap + 1])
            self.assertEqual(t % grid, 0)
        for (i, t), (j, u) in pairwise(cuts):
            # Growth in gap i is already spent, growth in gap j is included.
            self.assertGreaterEqual(j - i, bundle)
            self.assertGreater(u, t)
            self.assertEqual((u - t) % grid, 0)
            self.assertLessEqual(u - t, count * bundle * ratio * grid)

    def test_two_bins(self):
        # This includes every binary label word, and all legal gap lengths.
        for gaps in product((1, 2, 3), repeat=9):
            self.check_cuts(gaps, bundle=1, ratio=2, bins=2, pairs=1)

    def test_nested_stretches(self):
        for bins, pairs, bundle, ratio in ((3, 2, 4, 13), (4, 3, 5, 4096)):
            # One short of the threshold, with exactly 2K top labels at each
            # level. Adding a bottom label at one end forces full descent.
            labels = []
            for level in range(bins):
                labels = (labels + [level]) * (2 * pairs) + labels
            for full in ([0] + labels, labels + [0], labels + [bins - 1]):
                gaps = []
                for i, label in enumerate(full):
                    block = [1] * bundle
                    block[i % bundle] = (
                        ratio ** (label + 1) - 1 if i % 2 else ratio**label
                    )
                    gaps.extend(block)
                gaps.extend([ratio**bins - 1] * bundle)  # Unused remainder.
                self.check_cuts(gaps, bundle, ratio, bins, pairs)
