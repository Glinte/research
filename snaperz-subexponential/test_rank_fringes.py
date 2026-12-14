import unittest
from collections import Counter

from pruned_forest import positions
from rank_fringes import census, contexts, decode, encode, exceptions, plateaus
from wall_schedule import Schedule, clocks


def triples(paths):
    n = len(paths)
    for i in range(1, n):
        yield paths[i], paths[i+1], paths[min(n, i+2)]


def window(y, z, start, end):
    return tuple((y[t], z[t]) if 0 <= t < len(y) else None
                 for t in range(start, end))


class RankFringesTest(unittest.TestCase):
    def test_components_with_stays(self):
        for n in range(2, 26):
            paths = positions(n)
            top, data = encode(paths)
            trees, roots = Schedule().forest(n)
            ticks = clocks(trees)
            detached = Counter()

            def visit(i):
                _, m, children = trees[i]
                pieces = ["U"]
                for j, child in enumerate(children):
                    word = visit(child)
                    if trees[child].mass < m:
                        h, r, _ = trees[child]
                        detached[r, h, word] += 1
                    else:
                        if j:
                            pieces.append("S"*ticks[children[j-1]].extra)
                        pieces.append(word)
                return "".join(pieces)+"D"

            physical = "".join(visit(i)+"S"*ticks[i].extra for i in roots)
            self.assertEqual(physical, top[1-n:]+top[:1-n])
            self.assertEqual(detached, Counter((i, paths[i][s], w)
                                               for (i, s), w in data.items()))

    def test_literal_positions(self):
        for n in range(1, 30):
            paths = positions(n)
            top, data = encode(paths)
            result = decode(n, top, data)
            for i, x in paths.items():
                self.assertEqual(list(result[i]), list(x))
            if n % 2 == 0:
                self.assertNotIn("S", top)
                self.assertTrue(all(i % 2 == 0 and "S" not in w
                                    for (i, _), w in data.items()))

    def test_trie_and_matching(self):
        for n in (13, 14, 15, 16, 21):
            for x, y, z in triples(positions(n)):
                for r in (1, 5):
                    bad = exceptions(x, y, z, r)
                    ids, raw, live = {}, {}, {}
                    self.assertEqual(len(bad) % 2, 0)
                    for s, e, records in contexts(y, z, r):
                        self.assertEqual(len(records), 2*(e-s-1))
                        for a, (t, key) in enumerate(records):
                            b = s if a < e-s-1 else e
                            label = b < t, window(y, z, min(t, b)-r, max(t, b)+r+1)
                            self.assertEqual(ids.setdefault(label, key), key)
                            self.assertEqual(raw.setdefault(key, label), label)
                            if s not in bad:
                                self.assertEqual(live.setdefault(label, x[t]), x[t])

    def test_window_determines_unexceptional_factors(self):
        for n in (13, 14, 15, 16):
            for x, y, z in triples(positions(n)):
                r = 2
                bad = exceptions(x, y, z, r)
                for k in (1, 2, 4, 8, 16):
                    skip = set()
                    for s, e in plateaus(y):
                        if s in bad:
                            skip.update(range(s+2-k, e))
                        if e-s > r:
                            skip.update(range(s+1, e-k+1))
                    seen = {}
                    for a in range(len(x)-k+1):
                        if a not in skip:
                            key = window(y, z, a-2*r, a+k+2*r)
                            factor = x[a:a+k]
                            self.assertEqual(seen.setdefault(key, factor), factor)

    def test_census(self):
        self.assertEqual(census(positions(27), 27),
                         (5634, 6927, 37, 8, 4, 45, 85, 884))
        self.assertEqual(census(positions(34), 34),
                         (8920, 11007, 27, 6, 12, 38, 71, 978))
        with self.assertRaises(ValueError):
            census(positions(4), 0)

    def test_nonpeak_can_conflict_with_peak(self):
        paths = positions(15)
        x, y, z = (paths[i] for i in (12, 13, 14))
        self.assertGreater(y[75], y[76])
        self.assertLess(y[84], y[85])
        self.assertEqual(window(y, z, 76, 80), window(y, z, 87, 91))
        self.assertEqual((x[77], x[88]), (11, 9))
        self.assertTrue({76, 85} & exceptions(x, y, z, 1))
