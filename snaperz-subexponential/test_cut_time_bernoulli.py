import unittest
from collections import Counter
from itertools import product

from cut_time_bernoulli import frontier, inverse_segment, response, vertical
from cut_time_current import _records, observe, update


def marked(w, k):
    if w[0]:
        return False
    height = count = i = 0
    while count < k:
        height += 1 - 2 * w[i]
        i = (i - 1) % len(w)
        if not w[i]:
            count += 1
            if height <= 0:
                return False
    return True


class BernoulliTests(unittest.TestCase):
    def test_rectangle(self):
        for size in range(1, 11):
            for width in range(1, size + 1):
                for left in (0, 1):
                    outputs = set()
                    for word in product((0, 1), repeat=size):
                        trace, end = vertical(word[:width], word[width:], left)
                        out = trace + end
                        self.assertEqual(sum(word), sum(out))
                        outputs.add(out)
                    self.assertEqual(len(outputs), 2**size)

    def test_inverse(self):
        for n in range(3, 12):
            for w in product((0, 1), repeat=n):
                if all(w):
                    continue
                new, c = update(w)
                start = next(
                    (i for i in range(n) if (new + new)[i : i + 3] == (0, 0, 0)), None
                )
                if start is None:
                    continue
                segment = (new * 3)[start : start + 3 + n]
                old = inverse_segment(segment)
                for k, pair in enumerate(old, start + 3):
                    self.assertEqual(pair, (w[k % n], 1 - c[k % n]))

    def test_frontier(self):
        for t in range(1, 8):
            counts = Counter()
            for word in product((0, 1), repeat=2 * t):
                lost, right = frontier(word[:t], word[t:])
                counts[lost] += 1
                for bit in (0, 1):
                    _, row = vertical(word[:t], word[t:], bit)
                    self.assertEqual(right, row[sum(lost) :])
            self.assertEqual(set(counts.values()), {2**t})

    def test_resets(self):
        for n in range(12):
            for word in product((0, 1), repeat=n):
                out = response(word)
                for i in _records(word):
                    self.assertEqual(out[i + 1 :], response(word[i + 1 :]))

    def test_markers(self):
        for n in range(1, 11):
            for w in product((0, 1), repeat=n):
                for t in range(n):
                    if not marked(w, t + 1):
                        continue
                    u = observe(w, t)
                    y = w
                    for _ in range(t):
                        y = update(y)[0]
                    self.assertEqual((y + y)[n - t : n + 1], response(u))
