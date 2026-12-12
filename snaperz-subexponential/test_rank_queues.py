import unittest
from bisect import bisect_left
from random import Random

from rank_contour import Tour, mate, move, parent, tree_step
from rank_queues import Queue, nested


def _tour(n):
    v = (0,)*n
    for _ in range(Tour(n).size):
        for i in range(1, n):
            yield v, i
            v = tree_step(v, i)


def _pairs(n):
    t = Tour(n)
    slots = dict(zip(_tour(n), range(t.slots)))
    pairs = [[] for _ in range(n)]
    for (d, i), a in slots.items():
        u = mate(d, i)
        if u[i] > d[i]:
            pairs[i].append((a, slots[u, i]))
    return pairs


class RankQueueTests(unittest.TestCase):
    def test_contraction(self):
        for n in range(2, 10):
            smaller = [[] for _ in range(n)]
            if n == 2:
                smaller[1].append((0,))
            else:
                for u, i in _tour(n-1):
                    smaller[i].append(u)
                smaller[-1] = smaller[1][1:]+smaller[1][:1]
            high = [[] for _ in range(n)]
            low = [[] for _ in range(n)]
            non_tree = [[] for _ in range(n)]
            for d, i in _tour(n):
                y = move(d, i)
                z = d[:i]+d[i+1:]
                if y[i] < d[i]:
                    high[i].append(z)
                    if parent(d) != i:
                        non_tree[i].append(z)
                if y[i] > d[i] and parent(y) != i:
                    low[i].append(z)
            self.assertEqual(high, smaller)
            self.assertEqual(low, non_tree)

    def test_queues(self):
        for n in range(2, 8):
            t = Tour(n)
            pairs = _pairs(n)
            self.assertEqual(sum(map(len, pairs)), (n-1)*t.cat[n-1]-t.size+1)
            for i in range(1, n):
                q = Queue(t, i)
                self.assertEqual(q.size, len(pairs[i]))
                for j, (a, b) in enumerate(pairs[i]):
                    self.assertLess(a, b)
                    self.assertEqual(q.select(j), (a, b))
                    self.assertEqual(q.prefix(a)[0], j)
                    self.assertEqual(q.prefix(b)[1], j)
                self.assertEqual(q.prefix(t.slots), (q.size, q.size))

    def test_interlacement(self):
        n = 8
        rng = Random(134)
        t = Tour(n)
        pairs = _pairs(n)
        for _ in range(90):
            a, b = rng.choice(rng.choice(pairs[1:]))
            q = Queue(t, rng.randrange(1, n))
            got = [0]*q.size
            for first, last, sign in q.crossings(a, b):
                for j in range(first, last):
                    got[j] += sign
            self.assertEqual(got, [(a < c < b)-(a < d < b) for c, d in pairs[q.i]])
            self.assertEqual(list(range(*q.inside(a, b))),
                             [j for j, (c, d) in enumerate(pairs[q.i]) if a < c < d < b])

    def test_depth(self):
        for n in range(3, 11):
            ends = []
            for _, b in sorted(pair for q in _pairs(n) for pair in q):
                j = bisect_left(ends, -b)
                ends[j:j+1] = [-b]
            self.assertEqual(len(ends), n-3)
        for n in (*range(3, 16), 27):
            t = Tour(n)
            a, b = -1, t.slots
            chain = list(nested(n))
            self.assertEqual(len(chain), n-3)
            for d, i in chain:
                c = t.locate(d, i).slot
                e = t.locate(mate(d, i), i).slot
                self.assertTrue(a < c < e < b)
                a, b = c, e

    def test_implicit(self):
        for n in (15, 23, 33):
            t = Tour(n)
            q = Queue(t, n//3)
            j = 3*q.size//7
            a, b = q.select(j)
            self.assertEqual(q.prefix(a)[0], j)
            self.assertEqual(q.prefix(b)[1], j)
            x, k = t.slot(a)
            self.assertEqual(t.slot(b), (mate(x, k), k))
