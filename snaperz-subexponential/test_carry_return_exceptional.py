"""Enumerate tested-factor families and validate LP certificates."""

from fractions import Fraction
from importlib.util import find_spec
from itertools import product
from random import Random
import unittest

from carry_return_exceptional import Families, history, lengths
from snaperz import reference_count


def tested(d, word):
    for k in lengths(len(word)):
        for i in range(len(word)-k+1):
            yield d, word[i:i+k]


def literal(table, active):
    seen = {table.nodes[i] for i in active}
    forced = {v for v in table.nodes if v[0] == 1}
    for d, word in seen:
        forced.update(tested(d, word))
    if not seen >= forced:
        return None
    count = {}
    for d, word in seen:
        for m in range(2, table.q//d+1):
            if all(v in seen for a in range(m) for v in tested(d*m, word[a::m])):
                break
        else:
            key = d, len(word)
            count[key] = count.get(key, 0)+1
    return max((Fraction(c, k) for (_, k), c in count.items()), default=Fraction())


def enumerate_minimum(table):
    fixed = table.close(())
    optional = sorted(set(range(len(table.nodes)))-fixed)
    answer = None
    for flags in product((False, True), repeat=len(optional)):
        active = fixed | {i for i, flag in zip(optional, flags) if flag}
        val = literal(table, active)
        if val is not None and (answer is None or val < answer):
            answer = val
    return answer


class Tests(unittest.TestCase):
    def test_histories(self):
        for n in range(3, 11):
            for mode in 'ARVP':
                word = history(n, mode, 0)
                self.assertEqual(len(word), reference_count(n)['period'])
        for args in [(1, 'V', 0), (3, 'A', 3), (4, 'V', 0, 1)]:
            with self.assertRaises(ValueError):
                history(*args)

    def test_closure(self):
        rng = Random(390)
        for q in range(1, 6):
            for n in (3, 12, 21, 43):
                x = bytes(rng.randrange(2) for _ in range(n))
                f = Families(x, q)
                for _ in range(10):
                    active = f.close(i for i in range(len(f.nodes)) if rng.randrange(3) == 0)
                    self.assertEqual(f.score(active), literal(f, active))
        with self.assertRaises(ValueError):
            Families(b'11011', 1).score(set())

    def test_arbitrary_prices(self):
        rng = Random(412)
        for q in (1, 2, 3):
            f = Families(b'0110101100110', q)
            optimum = enumerate_minimum(f)
            for _ in range(10):
                prices = [rng.random() for _ in f.rows()]
                self.assertLessEqual(f.dual_bound(prices), optimum)
        f = Families(b'01100', 1)
        self.assertEqual(f.dual_bound([1, 1]), Fraction(1, 5))

    @unittest.skipUnless(find_spec('scipy'), 'SciPy optional for LP search')
    def test_bounds(self):
        for q in (1, 2, 3):
            for word in (b'011', b'0000000000000', b'0100110010100'):
                f = Families(word, q)
                hi_best = enumerate_minimum(f)
                lo, hi = f.solve()
                self.assertLessEqual(lo, hi_best)
                self.assertLessEqual(hi_best, hi)
                self.assertLessEqual(hi, 4*q*q*lo+Fraction(1, 100000))
                if q == 1:
                    self.assertEqual(hi, hi_best)
                for limit in (4, 7, 10):
                    partial = Families(word, q, limit=limit)
                    lower, upper = partial.solve()
                    self.assertLessEqual(lower, hi_best)
                    self.assertLessEqual(hi_best, upper)


if __name__ == '__main__':
    unittest.main()
