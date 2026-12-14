import unittest
from itertools import product

from cut_reflection import contact_conjugator
from height_queue import triangular
from height_rows import (
    back,
    branch,
    cone,
    contact_interval,
    lifts,
    local,
    saturated,
    state,
    strip,
    window,
    zero_step,
)
from queue_cycles import cycles, step
from snaperz import states


class HeightRowsTests(unittest.TestCase):
    def test_zero_transport(self):
        for n in range(1, 9):
            for q in states(n):
                b = [0]
                for v in contact_conjugator(q):
                    b.append(b[-1]+v-1)
                self.assertEqual(b.pop(), 0)
                for a in lifts(tuple(b)):
                    for left in (0, n):
                        (l, r), (x, y) = zero_step(a, (left, left+n))
                        out, new = step(q, x)
                        self.assertEqual(out, y)
                        self.assertEqual(contact_interval(a, l, r), contact_conjugator(new))

    def test_zero_paths(self):
        for choices in range(2):
            columns = list(branch(650, choices))
            d = len(columns[-1])
            cuts = tuple(range(d+1))
            queues = [(1,)]*d
            for a in columns[1:]:
                cuts, bits = zero_step(a, cuts)
                self.assertEqual(cuts[-1]-cuts[0], d)
                for j, q in enumerate(queues):
                    out, queues[j] = step(q, bits[j])
                    self.assertEqual(out, bits[j+1])
                    z = contact_interval(a, cuts[j], cuts[j+1])
                    self.assertEqual(z, contact_conjugator(queues[j]))

    def test_extensions(self):
        for d in range(1, 7):
            for a in product(range(4), repeat=d):
                if min(a) or any(x > a[(s+1) % d]+1 for s, x in enumerate(a)):
                    continue
                children = lifts(a)
                self.assertEqual(len(children) == 2, saturated(a) and not a.count(0) % 2)
                for b in children:
                    self.assertEqual(back(b), a*(len(b)//d))
                    self.assertEqual(min(b), 0)
                    self.assertEqual(saturated(a), max(b) == 1)
                    self.assertEqual(len(b) == 2*d, saturated(a) and a.count(0) % 2 == 1)
                if max(a) > 0:
                    b = back(a)
                    self.assertIn(a, lifts(b))
                    for s in range(d):
                        self.assertEqual(local(window(a, s, b[s]+3))[0], b[s])

    def test_states(self):
        for choices in range(2):
            rows = list(branch(500, choices))
            for t, a in enumerate(rows):
                if t > 1 and len(a) > len(rows[t-1]):
                    strip(a)
                for s in range(len(a)):
                    w = tuple(b[s % len(b)] for b in rows[:t+1])
                    v = tuple(b[(s+1) % len(b)] for b in rows[:t+1])
                    self.assertEqual(triangular(w), v)
                    if t <= 34:
                        self.assertEqual(state(window(a, s, 2*t), t), w)

    def test_branching(self):
        for t in (15, 16, 303, 304, 451, 452):
            frontier = [(0,)]
            for _ in range(t):
                frontier = [b for a in frontier for b in lifts(a)]
            self.assertEqual(sorted(len(b) for b in frontier),
                             sorted(len(c) for c, _ in cycles((1,), t)))

    def test_window(self):
        for choices in range(2):
            rows = list(branch(650, choices))
            doubles = [j for j in range(1, len(rows)) if len(rows[j]) > len(rows[j-1])]
            for j in doubles:
                for i in doubles:
                    if i >= j:
                        continue
                    words = []
                    for s in range(len(rows[j])):
                        w = window(rows[j], s, 2*(j-i)+2)
                        lookup = list(cone(w, j-i))
                        words.append(tuple(lookup[j-k][0] for k in doubles if i <= k <= j))
                    self.assertEqual(len(set(words)), 2**len(words[0]))


if __name__ == '__main__':
    unittest.main()
