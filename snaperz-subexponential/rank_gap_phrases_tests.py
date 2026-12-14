"""Compare pooled phrase ends, their ancestors and weighted binary profiles."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest
from collections import Counter
from types import SimpleNamespace

from rank_gap_escape import mirror
from rank_gap_forest import Forest
from rank_gap_phrases import Lap, Pruned
from rank_gap_profiles import Profiles, band
from rank_gap_novel_tests import component


def literal(words):
    """First occurrence by (time,site), including overlapping copies."""
    seen = set()
    ends = [[] for _ in words]
    for s in range(len(words[0])):
        for j, word in enumerate(words):
            for t in range(s+2, len(word)+1):
                piece = word[s:t]
                if (piece not in seen and len(set(piece)) > 1
                        and s == (ends[j][-1] if ends[j] else 0)):
                    ends[j].append(t)
                seen.add(piece)
    return ends


def slow_profiles(tree):
    """Try every weight threshold on the full set of profiles."""
    best = Counter()
    common = Counter()
    near = 0
    for threshold in set(tree.weights.values())-{0}:
        part = SimpleNamespace()
        part.n, part.first = tree.n, tree.first
        part.span = {v: t for v, t in tree.span.items() if tree.weights[v] >= threshold}
        part.children = {v: [e for e in group if e.event in part.span]
                         for v, group in tree.children.items()}
        profiles = Profiles(part)
        for p in profiles.all:
            if len(p) > 1 and band(p) and all(m == 2 for _, m in p[:-1]):
                depth = len(p)-1
                best[depth] = max(best[depth], threshold)
                tops = sum(profiles.labels[v] == p[0][0] and p in profiles.at[v]
                           for v in part.span)
                common[depth] = max(common[depth], min(tops, threshold))
                top, bottom = p[0][0], p[-1][0]
                if depth == 1 and top.right-bottom.cut+top.scale-bottom.scale <= (bottom.scale-1)//2:
                    near = max(near, min(tops, threshold))
    return best, common, near


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class PhraseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        source = pathlib.Path(__file__).with_name("rank_gap_novel.cpp")
        cls.exe = pathlib.Path(tmp.name)/"novel"
        subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", cls.exe], check=True)

    def phrases(self, n):
        lines = subprocess.check_output([self.exe, "--phrases", str(n)], text=True)
        return [list(map(int, line.split()[2:])) for line in lines.splitlines()]

    def test_exact_ends(self):
        for n in range(2, 13):
            rows = Lap(n).rows[1:]
            words = list(map(bytes, zip(*map(mirror, rows))))
            self.assertEqual(self.phrases(n), literal(words), n)

    def test_aligned_rectangles(self):
        for n in range(2, 16):
            lap = Lap(n)
            for j, ends in enumerate(self.phrases(n)):
                tree = Pruned(lap, j, ends)
                # Full enumeration, ordered by finish, grouping by the
                # preceding exterior hit instead of the next one.
                groups = {}
                best = (0, 0, 0)
                for k, end in enumerate(ends):
                    for i in range(k+1):
                        start = ends[i-1] if i else 0
                        a, b = component(lap.rows[start+1:end+1], j)
                        since = max((t for c in (a, b) for t in lap.hits[c] if t <= start),
                                    default=0)
                        key = a, b, since
                        limit, count = groups.get(key, (0, 0))
                        if start >= limit:
                            groups[key] = end, count+1
                            best = max(best, (count+1, a, b))
                self.assertEqual(tree.rectangles(lap, ends), best)
                self.assertLessEqual(tree.degree(), n*n*(3*best[0]+2))

    def test_first_marks(self):
        forks = 0
        for n in [*range(2, 20), 25, 29]:
            lap = Lap(n)
            forest = Forest(n)
            for j, ends in enumerate(self.phrases(n)):
                tree = Pruned(lap, j, ends)
                self.assertEqual(tree.weights[None], len(ends))
                self.assertLessEqual(tree.degree(), len(ends))
                for v in tree.first:
                    self.assertEqual(tree.first[v], forest.first[v])
                    self.assertEqual(tree.span[v], forest.span[v])
                    self.assertLessEqual(tree.weights[v], tree.span[v])
                for v, children in tree.children.items():
                    self.assertEqual(children, [e for e in forest.children[v]
                                                if e.event in tree.first])
                start = 0
                for end, parent in zip(ends, tree.parents, strict=True):
                    a, b = component(lap.rows[start+1:end+1], j)
                    if a or b < n:
                        t, c = next((t, c) for t in range(end+1, lap.period+1)
                                    for c in (a, b) if 0 < c < n
                                    and lap.rows[t][c]-lap.rows[t][c-1] <= 1)
                        u, lo, _ = tree.first[parent]
                        self.assertEqual((t, c), (u, lo+parent.cut))
                        self.assertLessEqual(t-tree.span[parent], start)
                    else:
                        self.assertIsNone(parent)
                    start = end
                scores = tree.scores()
                self.assertEqual(scores, slow_profiles(tree))
                forks += len(scores[0])
        self.assertGreater(forks, 0)


if __name__ == "__main__":
    unittest.main()
