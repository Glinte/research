from random import Random
import unittest

from carry_return_actions import BinaryActions, balanced, packed
from local_history import inverse
from snaperz import reference_count


def parity_tree(i, action, sizes):
    if len(sizes) == 1:
        return sizes[0]
    return balanced(sizes[::2]), balanced(sizes[1::2])


class ActionTests(unittest.TestCase):
    def test_domain(self):
        for n in (False, 0, 3.5):
            with self.assertRaises(ValueError):
                packed(n)
        with self.assertRaises(ValueError):
            packed(3, lambda i, a, sizes: (1, 1, 2))
        with self.assertRaises(ValueError):
            packed(3, lambda i, a, sizes: (sizes,))

    def test_periods(self):
        for n in range(1, 13):
            self.assertEqual(packed(n), reference_count(n))
        self.assertEqual(packed(13, parity_tree), reference_count(13))

    def test_offsets(self):
        rng = Random(296)
        for n in range(2, 8):
            c = BinaryActions(n, parity_tree)
            x = (n,) + (0,)*(n-1)
            rows, labels = [], []
            for _ in range(120):
                rows.append(x)
                labels.append(c.labels(x))
                c.put(x)
                x = inverse(x)
            for _ in range(45):
                start, length = rng.randrange(60), rng.randrange(1, 60)
                indexes = dict.fromkeys(c.histories, start)
                for key in rng.sample(list(indexes), rng.randrange(6)):
                    indexes[key] = rng.randrange(60)
                expected = next((t for t in range(length)
                                 if any(labels[s+t][k] != labels[start+t][k]
                                        for k, s in indexes.items())), length)
                result = c.agree(indexes, length, rows[start])
                self.assertEqual(result, expected)
                if result:
                    self.assertEqual(c.at(indexes, result-1), rows[start+result-1])

    def test_late_flip(self):
        c = BinaryActions(3)
        w = c.words
        x = (3, 0, 0)
        for _ in range(5):
            c.put(x)
            x = inverse(x)
        self.assertEqual(x, (3, 0, 0))
        length = 5 << 32
        starts = dict.fromkeys(c.histories, 0)
        for h in c.histories.values():
            for _ in range(32):
                h.data = w.join(h.data, h.data)
        self.assertEqual(c.agree(starts, length, x), length)
        h = c.histories[0, 'D', (2,)]
        h.data = w.join(w.slice(h.data, 0, length-1), w.letter(1-w.at(h.data, length-1)))
        self.assertEqual(c.agree(starts, length, x), length-1)
