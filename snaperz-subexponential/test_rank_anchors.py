import unittest

from rank_anchors import blocked, census, controls, group, positions, recover
from rank_fringes import contexts, exceptions, plateaus


class RankAnchorTest(unittest.TestCase):
    def test_strip_controls(self):
        for n in range(3, 18):
            paths = positions(n)
            for i in range(2, n):
                for j, mask, word in controls(paths, i, 3):
                    for a in range(max(1, i-3), i):
                        ranks = [paths[h] for h in range(a+1, j+1)]
                        rows = list(zip(*ranks))
                        start = len(rows)//3
                        result = recover(paths[a][start:], rows[start],
                                         word[start:], mask)
                        self.assertEqual(list(result), rows[start:])

    def test_covered_keys(self):
        for n in range(3, 21):
            paths = positions(n)
            for i, count, intervals in census(paths, 1, 2, 3):
                x, y, z = (paths[min(h, n)] for h in range(i, i+3))
                bad = exceptions(x, y, z, 1)
                self.assertEqual(len(bad), count)
                self.assertLessEqual(len(intervals), count)
                for l, r, j, mask, d in intervals:
                    self.assertTrue(i+1 <= j <= min(n, i+2))
                    self.assertTrue(1 <= d <= 3)
                    word = blocked(paths[j-1], paths[j]) if mask else paths[j+1]
                    self.assertEqual(word[l:r-d], word[l+d:r])
                outputs = {}
                for s, e, records in contexts(y, z, 1):
                    if any(w.start <= s+1 and w.end >= e for w in intervals):
                        continue
                    self.assertNotIn(s, bad)
                    for t, key in records:
                        self.assertEqual(outputs.setdefault(key, x[t]), x[t])

    def test_minimum_cover_of_fixed_interiors(self):
        for n in range(4, 17):
            paths = positions(n)
            for i in range(2, n):
                words = list(controls(paths, i, 2))
                y = paths[i+1]
                bad = exceptions(paths[i], y, paths[min(n, i+2)], 1)
                need = [(s+1, e) for s, e in plateaus(y) if s in bad]

                def possible(l, r):
                    return any(w[l+d:r] == w[l:r-d]
                               for _, _, w in words
                               for d in range(1, min(3, r-l)+1))

                cost = [0]
                for h, (_, r) in enumerate(need):
                    cost.append(1+min(cost[g] for g in range(h+1)
                                      if possible(need[g][0], r)))
                self.assertEqual(len(list(group(need, words, 3))), cost[-1])


if __name__ == "__main__":
    unittest.main()
