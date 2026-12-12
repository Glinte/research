from dataclasses import replace
from itertools import product
from random import Random
import unittest

from facilitated_sweep import fredkin_sweep
from residue_program import (Program, _INITIAL, _ROOT, _advance, _forest, count,
                             guards, search)
from snaperz import reference_count


def oracle_program(n, m, terminal, guard):
    """Minimize a clock given the entire root lap. For testing only."""
    s = root = '1'*n+'0'*(n-1)
    words = []
    while True:
        words.append(s)
        s = fredkin_sweep(s)
        if s == root:
            break
    nodes = {}
    value = 0
    for word in reversed(words[1:]):
        value -= int(word[-1]) if terminal else 1
        nodes[word] = (1, value % m)
    nodes[root] = (1, 0)
    tables = []
    for _ in range(len(s)):
        parents, classes = {}, {}
        for u in sorted({w[:-1] for w in nodes}):
            k = next(nodes[u+x][1] for x in '01' if u+x in nodes)
            choices = tuple((nodes[u+x][0], (nodes[u+x][1]-k) % m)
                            if u+x in nodes else (0, 0) for x in '01')
            parents[u] = (classes.setdefault(choices, len(classes)+1), k)
        tables.append(sum(classes, ()))
        nodes = parents
    return Program(n, m, terminal, guard, tuple(reversed(tables)))


def satisfies(edges, a, b, m):
    for i, j, d in edges:
        if a[i] is None or b[j] is None:
            if a[i] != b[j]:
                return False
        elif (b[j]-a[i]-d) % m:
            return False
    return True


class ResiduePrograms(unittest.TestCase):
    def test_synthesis(self):
        for n in range(1, 4):
            self.assertEqual(count(n, 2), reference_count(n))
        self.assertIsNone(search(3, 2, 1))
        self.assertIsNone(count(3, 1))
        for guard in ('walls', 'root', 'packed', ('00000', '11111')):
            p, a = search(3, 2, 2, guard=guard)
            self.assertEqual(a.verify(), p)
            for raw in product('01', repeat=5):
                x = ''.join(raw)
                u, v = a.value(x), a.value(fredkin_sweep(x))
                self.assertEqual(u is None, v is None)
                if u is not None and x.count('1') == 3:
                    self.assertEqual((v-u) % 2, (1-p*(x == '11100')) % 2)

    def test_accepted_minimal_programs(self):
        for n in range(2, 12):
            target = reference_count(n)
            for terminal, m in ((True, 2), (False, 4), (False, 13)):
                for guard in ('walls', 'root', 'packed'):
                    a = oracle_program(n, m, terminal, guard)
                    want = target['epsilon' if terminal else 'period'] % m
                    self.assertEqual(a.verify(), want)
                    rows, prev = (_INITIAL,), ()
                    layers = guards(n, guard)
                    for i, t in enumerate(a.layers):
                        rows = _advance(rows, prev, t, layers[i], m, terminal, i+1 == len(layers))
                        self.assertIsNotNone(rows)
                        prev = t
                    self.assertEqual(rows, want)

    def test_forests(self):
        rng = Random(87)
        for m in (2, 3, 4):
            assignments = tuple(product([None, *range(m)], repeat=2))
            for _ in range(100):
                edges = {(rng.randrange(2), rng.randrange(2), rng.randrange(m))
                         for _ in range(rng.randrange(12))}
                small = tuple(_forest(edges, m))
                for a in assignments:
                    for b in assignments:
                        self.assertEqual(satisfies(edges, a, b, m),
                                         satisfies(small, a, b, m))

    def test_exceptions(self):
        for n in range(2, 8):
            length = 2*n-1
            r = '1'*n+'0'*(n-1)
            exact = set()
            for k in range(length+1):
                exact.add('1'*k+'0'*(length-k))
                if k and k != n:
                    i = min(k-1, length-k)
                    exact.add('1'*(k-i)+'01'*i+'0'*(length-k-i))
            for guard in ('walls', tuple(sorted(exact-{r}))):
                masks = guards(n, guard)
                for x in product('01', repeat=length):
                    s = _ROOT
                    for bit, table in zip(x, masks):
                        s = table[s][int(bit)]
                    self.assertEqual(s == _ROOT, ''.join(x) == r)
                    self.assertEqual(bool(s), ''.join(x) in exact)

    def test_rejections(self):
        for args in ((1, 2, 2), (2, 1, 2), (2, 2, 0)):
            with self.assertRaises(ValueError):
                search(*args)
        with self.assertRaises(ValueError):
            guards(4, ('1110001',))
        a = oracle_program(4, 17, False, 'walls')
        with self.assertRaises(ValueError):
            replace(a, terminal=True).verify()
        with self.assertRaises(ValueError):
            replace(a, layers=a.layers[1:]).verify()


if __name__ == '__main__':
    unittest.main()
