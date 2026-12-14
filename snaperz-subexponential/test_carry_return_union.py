import itertools
import unittest

from carry_return_basis import conflict, path, totals
from carry_return_union import Trial, default_tag, packed
from snaperz import reference_count, states, sweep


def marked(k):
    for union in (False, True):
        for j in range(k):
            for x in itertools.product((0, 1), repeat=k-1):
                yield (0 if union else j+1,) + x[:j] + (1,) + x[j:] + (j,)


class UnionTests(unittest.TestCase):
    def test_packed(self):
        for n in range(1, 13):
            r = packed(n)
            target = reference_count(n)
            self.assertEqual((r.period, r.epsilon, r.pulses),
                             tuple(target[k] for k in ("period", "epsilon", "pulses")))
            root = x = (n,)+(0,)*(n-1)
            entries = {}
            while x not in entries:
                entries[x] = len(entries)
                self.assertEqual(r.phase(x), len(entries)-1)
                x = sweep(x)
            self.assertEqual(r.visits, sum(w[-1] for w in entries))
            if n <= 8:
                for x in states(n):
                    self.assertEqual(r.phase(x), entries.get(x))
            if n == 11:
                self.assertGreater(len(r.trials), 1)
                self.assertLess(r.trials[-1][1], r.period)
            self.assertLessEqual(len(r.trials), len(r.forced)+1)
            self.assertLess(len(r.forced), r.trials[-1][0])
            self.assertLessEqual(max(a for a, _ in r.trials), 2*r.trials[-1][0])
            pending = [r.start]
            seen = set(pending)
            for u in pending:
                self.assertEqual(u.birth, min(t for y, t in entries.items()
                                              if y[:len(u.prefix)] == u.prefix))
                for arcs in u.out.values():
                    for v in arcs:
                        if v is not r.end and v not in seen:
                            seen.add(v)
                            pending.append(v)
            self.assertLessEqual(r.forced, {u.prefix for u in pending})

    def test_literal_key(self):
        r = packed(7, tag=lambda word, phase, cut: word[:cut])
        self.assertEqual(len(r.trials), 1)
        self.assertEqual(r.trials[0][1], r.period)

    def test_marked(self):
        for k in range(1, 9):
            t = Trial(set(), default_tag)
            for phase, word in enumerate(marked(k)):
                found = path(t.start, t.end, word)
                if found is None:
                    self.assertIsNone(t.insert(word, phase))
                else:
                    self.assertEqual(found[0], phase)
            self.assertIsNone(conflict(t.start, t.end))
            self.assertEqual(totals(t.start, t.end)[0], k*2**k)
            self.assertEqual(t.insertions, k*(k+1))
            self.assertEqual(len(t.canonical), k*(k+1)+1)

    def test_split_on_new_anchor(self):
        t = Trial(set(), default_tag)
        self.assertIsNone(t.insert((0, 0), 0))
        self.assertIsNone(t.insert((1, 0), 1))
        self.assertEqual(t.insert((1, 1), 2), (1,))

    def test_invalid(self):
        for n in (False, 0, -1, 1.5):
            with self.assertRaises(ValueError):
                packed(n)


if __name__ == "__main__":
    unittest.main()
