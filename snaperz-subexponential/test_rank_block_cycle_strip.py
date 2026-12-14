"""Both extension graphs can have many independent cycles on the open strip."""

from collections import defaultdict
from unittest import TestCase

from rank_block_cycles import graph_counts
from test_rank_block_strip import CUTS, PERIOD, TYPES, mass, pieces, triples

D = 2*PERIOD


def passive(words, reverse, bit):
    base = words[0, 0]
    change = words[bit, bit]
    # At the chosen input cut this piece is independent of bit.
    return [
        {j: q[j] if (j < 17) == reverse else p[j] for j in CUTS}
        for p, q in zip(base, change, strict=True)
    ]


def segment(words, reverse, color, p):
    """Read in the tested direction, reversing each piece when going left."""
    q = p+1
    j = 17 if reverse else 13
    step = -1 if reverse else 1
    extra = passive(words, reverse, color)[::step]
    table = {}
    for pair in TYPES:
        macro = words[pair][::step] + extra
        table[pair] = bytes(row[j] for row in macro), bytes(map(mass, macro))
    output = [table[int(i % (3*p) in (0, p)), int(i % q == 0)] for i in range(6*p*q)]
    return tuple(map(b"".join, zip(*output, strict=True)))


class CycleStripTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.words = pieces()

    def test_patch(self):
        base = self.words[0, 0]
        for word in self.words.values():
            self.assertEqual([(x[15], x[16]) for x in word],
                             [(x[15], x[16]) for x in base])
        known = triples(base)
        for reverse in (False, True):
            word = passive(self.words, reverse, 1)
            self.assertTrue(triples(word) <= known)
            self.assertNotEqual(list(map(mass, word)), list(map(mass, base)))
        for (a, b), word in self.words.items():
            for j, first, event in [(13, 725, 205), (17, 728, 211)]:
                self.assertEqual(word[first][j], base[first][j]-2*a)
                self.assertEqual(word[event][j], base[event][j]-(4 if j == 17 else 1)*b)
                prior = range(first) if j == 13 else range(first+1, PERIOD)
                self.assertTrue(all(word[t][j] == self.words[0, b][t][j] for t in prior))

    def test_witnesses(self):
        p, q = 4, 5
        length = 3*p*q
        for reverse in (False, True):
            samples = [segment(self.words, reverse, bit, p) for bit in (0, 1)]
            self.assertEqual(samples[0][0], samples[1][0])
            event = PERIOD-1-728 if reverse else 725
            for d in ((q+1)*D, (2*p-1)*D):
                graphs = defaultdict(lambda: defaultdict(set))
                for i in range(length, 2*length):
                    if i % (3*p) not in (p, 2*p):
                        continue
                    end = i*D + event
                    for a, u in samples:
                        graphs[a[end-d:end]][u[end-d:end]].add(a[end])
                self.assertEqual(len(graphs), q)
                for graph in graphs.values():
                    self.assertEqual(graph_counts(graph.values()), (1, 0))
            # Aligned whole macro words, one per pair of independent phases.
            found = defaultdict(set)
            for i in range(length):
                for a, u in samples:
                    cuts = slice(i*D, (i+3*p)*D)
                    found[a[cuts]].add(u[cuts])
            self.assertEqual(len(found), length)
            self.assertEqual({len(values) for values in found.values()}, {2})
