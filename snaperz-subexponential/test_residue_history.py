"""Small-modulus predictions, including the ambiguity of positive zero residues."""

from random import Random
import unittest

from local_history import inverse
from residue_history import Residues, Table, letters, weights
from snaperz import reference_count


class ResidueTests(unittest.TestCase):
    def test_loss(self):
        for n in list(range(1, 21))+[35, 44]:
            cost = weights(n)
            value = [sum(a[x % q] for q, a in cost.items()) for x in range(2*n+1)]
            self.assertGreater(value[0], 0)
            self.assertEqual(value, [value[0]] + [0]*(n-1) + [value[0]]*(n+1))

    def test_false_positive(self):
        # Each modulus offers two consecutive genuine rows. They agree
        # on all flags, but site two is empty in the actual second row.
        n = 16
        table = Table(n)
        first = (n-2, 1, 0, 1) + (0,)*(n-4)
        self.assertEqual(inverse(first)[2], 0)
        starts = {}
        for j, q in enumerate(table.qs):
            x = (n-2-q, 1+q, 0, 1) + (0,)*(n-4)
            self.assertGreater(x[0], 1)
            y = inverse(x)
            self.assertEqual(y, (n-1-q, 0, q, 1) + (0,)*(n-4))
            table.put(x)
            table.put(y)
            for i in range(n):
                starts[i, q] = 2*j
        self.assertEqual(table.agree(starts, 2, first), 1)
        # Disabling only the histogram check exposes the wrong acceptance.
        table.loss = lambda node, q: 0
        self.assertEqual(table.agree(starts, 2, first), 2)

    def test_mixed_sources(self):
        rng = Random(7834)
        for n in range(3, 12):
            table = Table(n)
            x = (n,)+(0,)*(n-1)
            rows, codes = [], []
            for _ in range(80):
                x = inverse(x)
                rows.append(x)
                codes.append(dict(letters(x, table.qs)))
                table.put(x)
            for _ in range(50):
                t = rng.randrange(40)
                if rows[t][0] == n:
                    continue
                starts = dict.fromkeys(table.histories, t)
                for _ in range(rng.randrange(n)):
                    key = rng.choice(list(starts))
                    hits = [j for j in range(40) if codes[j][key] == codes[t][key]]
                    starts[key] = rng.choice(hits)
                cap = rng.randrange(1, 40)
                correct = next((k for k in range(cap) if rows[t+k][0] == n or any(
                    codes[a+k][key] != codes[t+k][key] for key, a in starts.items())), cap)
                self.assertEqual(table.agree(starts, cap, rows[t]), correct)
                self.assertEqual(table.at(starts, correct-1), rows[t+correct-1])

    def test_large_copy(self):
        table = Table(4)
        first = x = (2, 2, 0, 0)
        for _ in range(3):
            table.put(x)
            x = inverse(x)
        self.assertEqual(first, x)
        for h in table.histories.values():
            for _ in range(90):
                h.copy(0, table.w.size[h.data])
        starts = dict.fromkeys(table.histories, 0)
        length = 3 << 90
        self.assertEqual(table.agree(starts, length, first), length)

    def test_discovery(self):
        engine = Residues()
        for n in range(1, 14):
            out = engine.packed(n)
            self.assertEqual(out, reference_count(n))
            table = engine.table
            x = (n,)+(0,)*(n-1)
            for t in range(out["period"]-1):
                x = inverse(x)
                for key, code in letters(x, table.qs):
                    self.assertEqual(table.w.at(table.histories[key].data, t), code)
        self.assertGreater(engine.work.copied, 0)
