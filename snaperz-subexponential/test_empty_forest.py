from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from empty_forest import EmptyForest, arity_split
from support_mirror import codes
from wall_stacks import Count


def histories(n):
    x = (n,)+(0,)*(n-1)
    rows = [x]
    while (x := inverse_sweep(x)) != rows[0]:
        rows.append(x)
    return rows


def arities(rows):
    """Count runs of left-hand zeros between consecutive zero onsets."""
    n, p = len(rows[0]), len(rows)
    layers = []
    for h in range(1, n):
        counts = []
        for t in range(1-h, p+1-h):
            x, y = rows[(t-1) % p], rows[t % p]
            if x[h] and not y[h]:
                counts.append(0)
            if x[h-1] and not y[h-1]:
                counts[-1] += 1
        layers.append(counts)
    return layers


class EmptyRunsTest(TestCase):
    def test_unlabelled(self):
        for n in range(1, 25):
            rows = histories(n)
            raw = EmptyForest.from_arities(arities(rows))
            physical = EmptyForest.packed(n)
            self.assertEqual(raw.count(), physical.count())
            self.assertEqual(raw.count().period, len(rows))
            self.assertEqual(raw.count().visits, sum(x[-1] for x in rows))
            for table in (raw, physical):
                words = [table.supports(i) for i in range(n)]
                for t, x in enumerate(rows):
                    self.assertEqual(tuple(table.words.at(w, t) for w in words),
                                     codes(x))

    def test_repeated_trees(self):
        n = 11
        rows = histories(n)
        forest = EmptyForest.from_arities(arities(rows))
        initial = forest.count()
        p = initial.period
        w = forest.words
        for _ in range(71):
            forest.roots = w.join(forest.roots, forest.roots)
        self.assertEqual(forest.count(),
                         Count(p << 71, initial.visits << 71, initial.runs << 71))
        for i in range(n):
            word = forest.supports(i)
            self.assertEqual(w.size[word], p << 71)
            for t, x in enumerate(rows):
                self.assertEqual(w.at(word, t), codes(x)[i])
                self.assertEqual(w.at(word, t+(p << 70)), codes(x)[i])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            EmptyForest(0)
        with self.assertRaises(ValueError):
            EmptyForest.from_arities([[0, 0], [1]])
        with self.assertRaises(ValueError):
            arity_split([2, 1, 0])
        with self.assertRaises(IndexError):
            EmptyForest.packed(4).supports(4)
