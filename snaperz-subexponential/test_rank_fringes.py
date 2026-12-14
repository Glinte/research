import unittest

from pruned_forest import peaks, positions
from rank_fringes import census, contexts, decode, encode, exceptions


def triples(paths):
    n = len(paths)
    for i in range(1, n):
        yield paths[i], paths[i+1], paths[min(n, i+2)]


def window(y, z, start, end):
    return tuple((y[t], z[t]) if 0 <= t < len(y) else None
                 for t in range(start, end))


class RankFringesTest(unittest.TestCase):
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
                    for s, e in peaks(y):
                        if e == s+1:
                            continue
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
